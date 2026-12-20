//! Extensive residual Helmholtz energy A/(RT) [mol]. Coordinates are
//! temperature [K], volume [m³], amounts [mol], then active parameters.
use crate::{
    HelmholtzModel, PropertyActionStatus as Status, Workspace,
    parameters::{invalid, lift, require},
    with_workspace,
};
use epcsaft_core::{
    Failure, Jet, Parameters, Scalar,
    convergence::{Convergence, NumericalRank},
    implicit::Lanes,
    jet::{FirstJet, StateJet},
    numerical_policy::SolverOption,
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_eos::{
    State, Terms, Workspace as Scratch,
    association::{AcceptedCenter, SiteBase},
    charge_graph, energy,
    helmholtz::energy_ref,
};
use std::sync::{Arc, Weak};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DerivativeOrder {
    Value,
    Gradient,
    Hessian,
    StateHessian,
    FixedParameterHessian,
    FixedParameterGradient,
    FixedParameterStateHessian,
    PhaseHessian,
    /// Active parameter columns and the positive phase support.
    PhaseParameterGradient,
    PhaseParameterHessian,
    IsothermalPhaseHessian,
    PhaseGradient,
    IsothermalPhaseGradient,
}
use DerivativeOrder::*;
#[derive(Clone, Debug)]
struct Completion {
    owner: Weak<()>,
    t: f64,
    v: f64,
    amounts: Vec<f64>,
    columns: Vec<usize>,
    center: Option<AcceptedCenter>,
}
#[derive(Clone, Debug)]
pub struct HelmholtzDerivatives<B = f64> {
    pub value: B,
    pub gradient: Vec<B>,
    pub hessian: Vec<B>,
    pub volume_second_derivative: B,
    pub site_fractions: Vec<B>,
    pub site_sensitivity: Vec<B>,
    pub gradient_floor: B,
    pub first_numerical_failure: Option<Convergence>,
    pub rank_records: Vec<Arc<NumericalRank>>,
    completion: Option<Completion>,
}
impl<B: Scalar> Default for HelmholtzDerivatives<B> {
    fn default() -> Self {
        Self {
            value: B::ZERO,
            gradient: vec![],
            hessian: vec![],
            volume_second_derivative: B::ZERO,
            site_fractions: vec![],
            site_sensitivity: vec![],
            gradient_floor: B::ZERO,
            first_numerical_failure: None,
            rank_records: vec![],
            completion: None,
        }
    }
}
#[derive(Clone, Debug)]
pub struct PureIsothermalValues<B = f64> {
    pub derivative: HelmholtzDerivatives<B>,
    pub pressure: B,
    pub pressure_density_derivative: B,
    pub chemical_potential_over_rt: B,
}
struct Point<'a, B> {
    model: &'a HelmholtzModel,
    t: B,
    v: B,
    n: &'a [B],
    theta: Vec<f64>,
}
impl<'a, B: SiteBase> Point<'a, B> {
    fn new(model: &'a HelmholtzModel, t: B, v: B, n: &'a [B]) -> Self {
        Self {
            model,
            t,
            v,
            n,
            theta: model.active_parameter_values(),
        }
    }
    fn configure<S: Scalar>(&self, work: &mut Scratch<S>) {
        work.association.criterion = Some(
            self.model
                .solver_options()
                .criterion(SolverOption::Association),
        );
    }
    fn width(&self) -> usize {
        2 + self.n.len() + self.theta.len()
    }
    fn sweep<'w, const N: usize>(
        &self,
        seed: impl Fn(usize, usize) -> B,
        chart: &'w mut Chart<Jet<B, N>>,
        fixed: bool,
        need_site_derivatives: bool,
    ) -> Result<&'w Terms<Jet<B, N>>, Failure> {
        let seeded = |i, value| {
            let mut lanes = [B::ZERO; N];
            lanes[0] = value;
            for j in 0..Jet::<B, N>::order() {
                lanes[1 << j] = seed(i, j);
            }
            Jet::from_lanes(lanes)
        };
        let state = &mut chart.state;
        state.temperature = seeded(0, self.t);
        state.volume = seeded(1, self.v);
        state.touched.clear();
        for (i, (amount, &value)) in state.amounts.iter_mut().zip(self.n).enumerate() {
            *amount = seeded(i + 2, value);
            if amount.lanes()[1..].iter().any(|&x| x != B::ZERO) {
                state.touched.push(i);
            }
        }
        // The chart already owns all immutable lifted parameters. Seed only
        // active slots, then restore them even when the EOS refuses the sweep.
        let p = &mut chart.parameters;
        let active = if fixed {
            &[][..]
        } else {
            self.model.active_parameters()
        };
        for (i, a) in active.iter().enumerate() {
            let value = seeded(i + 2 + self.n.len(), B::from_f64(self.theta[i]));
            let slots = a.family.slots(p, 0);
            for &k in &a.indices {
                slots[k] = value;
            }
        }
        self.configure(&mut chart.work);
        chart
            .work
            .association
            .request_sweep(&p.fixed, need_site_derivatives);
        let terms = energy_ref(state, p, &mut chart.work);
        for a in active {
            let slots = a.family.slots(p, 0);
            let original = a.family.values(self.model.parameters());
            for &k in &a.indices {
                slots[k] = Jet::from_f64(original[k]);
            }
        }
        let terms = terms?;
        if !terms.residual.is_finite() {
            return Err(Failure::Arithmetic(
                "nonfinite residual Helmholtz derivative",
            ));
        }
        Ok(terms)
    }
    fn second<'w>(
        &self,
        i: usize,
        j: usize,
        chart: &'w mut Chart<Jet<B, 4>>,
        need_site_derivatives: bool,
    ) -> Result<&'w Terms<Jet<B, 4>>, Failure> {
        self.sweep(
            |axis, bit| if axis == [i, j][bit] { B::ONE } else { B::ZERO },
            chart,
            i.max(j) < 2 + self.n.len(),
            need_site_derivatives,
        )
    }
}
// The state workspace may also be supplied explicitly, including for a
// different model. Never reuse lifted constants across model identities.
enum StateData {
    Pure(Box<Packed<9>>),
    Binary(Box<Packed<12>>),
    Mixture(Box<Packed<15>>),
}
// A single model can alternate between different liquid and vapor supports.
// Keep each used layout warm, including its lifted immutable parameters.
#[derive(Default)]
pub(crate) struct StateChart {
    data: Option<StateData>,
    labelled: [Slot; 5],
    gradients: [Slot; 8],
    owner: Weak<()>,
    two: Option<Box<Packed<6>>>,
    three: Option<Box<Packed<10>>>,
    five: Option<Box<Packed<21>>>,
    six: Option<Box<Packed<28>>>,
    seven: Option<Box<Packed<36>>>,
    ten: Option<Box<Packed<66>>>,
}
impl StateChart {
    pub(crate) fn thermal_terms(&self) -> Option<&Terms<StateJet<f64, 6>>> {
        self.two.as_ref()?.work.last.as_deref()
    }

    fn for_model<'a>(
        density: &'a mut crate::density::DensityWorkspace,
        model: &HelmholtzModel,
    ) -> &'a mut Self {
        let owner = model.identity();
        let chart = &mut density.state_chart;
        if chart.as_ref().is_none_or(|c| !c.owner.ptr_eq(&owner)) {
            *chart = Some(Self {
                owner,
                ..Self::default()
            });
        }
        chart.as_mut().unwrap()
    }

    fn labelled<B: SiteBase, const N: usize>(&mut self, p: &Parameters) -> &mut Chart<Jet<B, N>> {
        self.labelled[Jet::<B, N>::order() - 1].get(p)
    }
}

// Each labelled order can alternate between binary64 and wider replay.
// Each compact layout has its own slot, so changes in phase support stay warm.
#[derive(Default)]
struct Slot(Option<Box<dyn std::any::Any + Send + Sync>>);
impl Slot {
    fn get<S: Lanes>(&mut self, p: &Parameters) -> &mut Chart<S> {
        if self.0.as_ref().is_none_or(|v| !v.is::<Chart<S>>()) {
            self.0 = Some(Box::new(Chart::<S>::new(p)));
        }
        self.0.as_mut().unwrap().downcast_mut().unwrap()
    }
}

struct Chart<S: Scalar> {
    parameters: Parameters<S>,
    state: State<S>,
    work: Scratch<S>,
}
type Packed<const N: usize> = Chart<StateJet<f64, N>>;
impl<S: Lanes> Chart<S> {
    fn new(p: &Parameters) -> Self {
        Self {
            parameters: lift(p, &[], &[]),
            state: State::new(S::ZERO, S::ZERO, vec![S::ZERO; p.component_count()]),
            work: Scratch::default(),
        }
    }
}

#[derive(Clone, Copy)]
enum Sites<'a> {
    Full,
    EnergyOnly(Option<&'a AcceptedCenter>),
}
impl<S: Lanes<Real = f64>> Chart<S> {
    fn seed(&mut self, point: &Point<'_, f64>, axes: &[usize]) {
        point.configure(&mut self.work);
        self.state.temperature = S::constant(point.t);
        self.state.volume = S::constant(point.v);
        self.state.touched.clear();
        for (v, &n) in self.state.amounts.iter_mut().zip(point.n) {
            *v = S::constant(n);
        }
        for (i, &axis) in axes.iter().enumerate() {
            let value = match axis {
                0 => &mut self.state.temperature,
                1 => &mut self.state.volume,
                _ => {
                    self.state.touched.push(axis - 2);
                    &mut self.state.amounts[axis - 2]
                }
            };
            value.set(S::first_lane(i), 1.);
        }
    }
}
impl<const N: usize> Packed<N> {
    fn full(
        &mut self,
        point: &Point<'_, f64>,
        columns: &[usize],
        result: &mut [f64],
        mut gradients: Option<&mut HelmholtzDerivatives>,
        sites: Sites<'_>,
    ) -> Result<usize, Failure> {
        let width = point.width();
        let capacity = StateJet::<f64, N>::WIDTH;
        let mut sweep = |axes: &[usize]| -> Result<(), Failure> {
            self.seed(point, axes);
            if let Sites::EnergyOnly(center) = sites {
                self.work.association.request_energy_only(
                    point.model.identity(),
                    point.t,
                    point.v,
                    point.n,
                    center,
                );
            }
            let terms = match energy_ref(&self.state, &self.parameters, &mut self.work) {
                Ok(terms) => terms,
                Err(err) => {
                    // A refusal before association must not arm the next full sweep.
                    self.work.association = Default::default();
                    return Err(err);
                }
            };
            let f = terms.residual.lanes();
            if let Some(out) = &mut gradients {
                out.record_columns(axes, terms);
            }
            StateJet::<f64, N>::pairs(|lane, i, j| {
                if i < axes.len() {
                    let (a, b) = (axes[i], axes[j]);
                    result[a * width + b] = f[lane];
                    result[b * width + a] = f[lane];
                }
            });
            Ok(())
        };
        if columns.len() <= capacity {
            sweep(columns)?;
            return Ok(1);
        }

        // Each pair of half-width blocks covers its off-diagonal rectangle
        // and both diagonal triangles. Preserve the label order within pairs.
        let block = capacity / 2;
        let mut sweeps = 0;
        let mut axes = [0; N];
        for (k, right) in columns.chunks(block).enumerate().skip(1) {
            axes[block..block + right.len()].copy_from_slice(right);
            for left in columns.chunks(block).take(k) {
                axes[..block].copy_from_slice(left);
                sweep(&axes[..block + right.len()])?;
                sweeps += 1;
            }
        }
        Ok(sweeps)
    }

    fn evaluate(
        &mut self,
        point: &Point<'_, f64>,
        amounts: &[usize],
        out: &mut HelmholtzDerivatives,
    ) -> Result<(), Failure> {
        let width = point.width();
        point.configure(&mut self.work);
        let block = StateJet::<f64, N>::WIDTH - 2;
        self.state.temperature = StateJet::seed(point.t, 0);
        self.state.volume = StateJet::seed(point.v, 1);
        out.hessian.resize(width * width, 0.);
        for chunk in amounts.chunks(block) {
            self.state.touched.clear();
            self.state.touched.extend(chunk.iter().map(|i| i - 2));
            for (v, &n) in self.state.amounts.iter_mut().zip(point.n) {
                *v = StateJet::constant(n);
            }
            for (i, &axis) in chunk.iter().enumerate() {
                self.state.amounts[axis - 2] = StateJet::seed(point.n[axis - 2], i + 2);
            }
            let terms = energy_ref(&self.state, &self.parameters, &mut self.work)?;
            let f = terms.residual.lanes();
            let record = |row: &mut [f64], values: &[f64]| {
                row[..2].copy_from_slice(&values[1..3]);
                for (&axis, &value) in chunk.iter().zip(&values[3..]) {
                    row[axis] = value;
                }
            };
            record(&mut out.gradient, f);
            for (row, fraction) in out
                .site_sensitivity
                .chunks_mut(width)
                .zip(&terms.site_fraction)
            {
                record(row, fraction.lanes());
            }
            StateJet::<f64, N>::pairs(|k, i, j| {
                if i < chunk.len() + 2 {
                    let axis = if i < 2 { i } else { chunk[i - 2] };
                    out.hessian[axis * width + j] = f[k];
                    out.hessian[j * width + axis] = f[k];
                }
            });
        }
        Ok(())
    }
}

impl<const N: usize> Chart<FirstJet<f64, N>> {
    fn first(
        &mut self,
        point: &Point<'_, f64>,
        axes: &[usize],
        out: &mut HelmholtzDerivatives,
        center: &mut Scratch<f64>,
        capture: bool,
    ) -> Result<Option<AcceptedCenter>, Failure> {
        self.seed(point, axes);
        if capture {
            self.work.association.request_capture(
                point.model.identity(),
                point.t,
                point.v,
                point.n,
            );
        }
        let terms = energy_ref(&self.state, &self.parameters, &mut self.work)?;
        out.record_columns(axes, terms);
        // Only the leading block contains T or V. Retain its primal record
        // for the Newton trace, uncertainty and first-failure reporting.
        if axes[0] < 2 {
            out.value = terms.residual.center();
            out.site_fractions
                .extend(terms.site_fraction.iter().map(|s| s.center()));
            center
                .association
                .diagnostics
                .clone_from(&self.work.association.diagnostics);
        }
        Ok(self.work.association.accepted_center())
    }
}
impl Point<'_, f64> {
    // Keep the full site lift on the three- and five-axis charts. Changing
    // its last-bit rounding moves caloric backward errors and reactive TP
    // cancellation outside the independently qualified replay bounds.
    fn phase_energy_only(&self, columns: &[usize]) -> bool {
        columns.len() > StateJet::<f64, 21>::WIDTH
            && self.model.parameters().site_count() != 0
            && !self.n.contains(&0.)
    }
    fn first_block(
        &self,
        ws: &mut Workspace,
        axes: &[usize],
        out: &mut HelmholtzDerivatives,
        capture: bool,
    ) -> Result<Option<AcceptedCenter>, Failure> {
        let slot = &mut StateChart::for_model(&mut ws.density, self.model).gradients
            [axes.len().min(8) - 1];
        macro_rules! block {
            ($n:literal) => {
                slot.get::<FirstJet<f64, $n>>(self.model.parameters())
                    .first(self, axes, out, &mut ws.center, capture)?
            };
        }
        let token = match axes.len() {
            1 => block!(2),
            2 => block!(3),
            3 => block!(4),
            4 => block!(5),
            5 => block!(6),
            6 => block!(7),
            7 => block!(8),
            _ => block!(11),
        };
        ws.counters.forward += 1;
        Ok(token)
    }
    // A packed refusal can precede a different scalar or earlier label failure.
    // Replay in the original order to retain the authoritative cause.
    fn center(
        &self,
        ws: &mut Workspace,
        axes: &[usize],
        out: &mut HelmholtzDerivatives,
        capture: bool,
    ) -> Result<(usize, Option<AcceptedCenter>), Failure> {
        let p = self.model.parameters();
        if !axes.is_empty()
            && let Ok(token) = self.first_block(ws, axes, out, capture)
        {
            return Ok((axes.len(), token));
        }
        self.configure(&mut ws.center);
        let center = energy(
            &State::new(self.t, self.v, self.n.to_vec()),
            p,
            &mut ws.center,
        )?;
        out.value = center.residual;
        out.site_fractions = center.site_fraction;
        ws.counters.forward += 1;
        Ok((0, None))
    }
}

pub(crate) enum Columns<'a> {
    Order(DerivativeOrder),
    OccupiedState,
    Thermal(&'a mut [Status]),
}

impl HelmholtzModel {
    pub fn evaluate(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        order: DerivativeOrder,
    ) -> Result<HelmholtzDerivatives, Failure> {
        with_workspace(self, |ws| self.evaluate_point(ws, t, v, n, order))
    }
    pub fn evaluate_point(
        &self,
        ws: &mut Workspace,
        t: f64,
        v: f64,
        n: &[f64],
        order: DerivativeOrder,
    ) -> Result<HelmholtzDerivatives, Failure> {
        self.evaluate_columns(ws, t, v, n, Columns::Order(order))
    }

    pub(crate) fn evaluate_columns(
        &self,
        ws: &mut Workspace,
        t: f64,
        v: f64,
        n: &[f64],
        mut selection: Columns<'_>,
    ) -> Result<HelmholtzDerivatives, Failure> {
        self.validate_point(t, v, n)?;
        let p = self.parameters();
        let order = match selection {
            Columns::Order(order) => order,
            Columns::OccupiedState => PhaseHessian,
            Columns::Thermal(_) => FixedParameterGradient,
        };
        let occupied_state = matches!(selection, Columns::OccupiedState);
        let thermal = matches!(selection, Columns::Thermal(_));
        let phase = matches!(
            order,
            PhaseGradient | PhaseHessian | IsothermalPhaseGradient | IsothermalPhaseHessian
        );
        let isothermal = matches!(order, IsothermalPhaseGradient | IsothermalPhaseHessian);
        let deferred = matches!(order, PhaseGradient | IsothermalPhaseGradient);
        let fixed = phase
            || matches!(
                order,
                FixedParameterGradient | FixedParameterHessian | FixedParameterStateHessian
            );
        let state = occupied_state || matches!(order, StateHessian | FixedParameterStateHessian);
        let gradient = deferred
            || matches!(
                order,
                Gradient | FixedParameterGradient | PhaseParameterGradient
            );
        let point = Point::new(self, t, v, n);
        let width = point.width();
        let physical = n.len() + 2;
        let mut columns = (usize::from(isothermal)..if fixed { physical } else { width })
            .filter(|&i| {
                !(phase || matches!(order, PhaseParameterGradient | PhaseParameterHessian))
                    || !(2..physical).contains(&i)
                    || n[i - 2] > 0.
            })
            .collect::<Vec<_>>();
        // Exclude refused dry ions before seeding. A first-order chart can
        // carry other zero amounts together. Replay individual directions
        // below if the EOS refuses any of them.
        if let Columns::Thermal(status) = &mut selection {
            let z = &p.fixed.charge_number;
            if !epcsaft_eos::helmholtz::has_ions(z, n) {
                columns.retain(|&i| {
                    if i >= 2 && z.get(i - 2).is_some_and(|&q| q != 0) {
                        status[i - 2] = Status::IonicInsertion;
                        return false;
                    }
                    true
                });
            }
        }
        if order != Value {
            let touched = columns
                .iter()
                .filter(|&&i| (2..physical).contains(&i))
                .map(|&i| i - 2)
                .collect::<Vec<_>>();
            charge_graph::charge_admissible(
                &p.fixed,
                n,
                if gradient { 1 } else { 2 },
                Some(&touched),
            )?;
        }
        let stationary = p.fixed.site_pathway.is_empty() && p.fixed.site_correction.is_empty();
        let mut out = HelmholtzDerivatives::default();
        if order != Value {
            out.gradient.resize(width, 0.);
            out.site_sensitivity.resize(width * p.site_count(), 0.);
        }
        // Public gradients retain individual zero-amount insertion checks.
        let occupied = columns
            .iter()
            .take_while(|&&i| i < physical && (thermal || i < 2 || n[i - 2] > 0.))
            .count();
        let first = if gradient {
            &columns[..occupied.min(10)]
        } else {
            &[]
        };
        let capture = stationary
            && ((deferred && point.phase_energy_only(&columns)) || (thermal && p.site_count() > 0));
        let (packed, center) = if p.site_count() == 0 {
            point.center(ws, first, &mut out, false)?
        } else {
            crate::workspace::with_trace_span_convergence("association_newton", || {
                let result = point.center(ws, first, &mut out, capture);
                let record = &ws.center.association.diagnostics.record;
                if result.is_ok() && record.stop == epcsaft_core::convergence::Stop::Converged {
                    crate::workspace::trace_probe_values(
                        "site_fractions",
                        &out.site_fractions,
                        0,
                        "",
                    );
                }
                (result, Some(record))
            })?
        };
        let diagnostics = &ws.center.association.diagnostics;
        out.first_numerical_failure = diagnostics.first.clone();
        out.rank_records
            .extend(diagnostics.record.rank.iter().cloned());
        if !out.value.is_finite() {
            return Err(Failure::Arithmetic("nonfinite residual Helmholtz value"));
        }
        if order == Value {
            return Ok(out);
        }
        let defect = diagnostics
            .record
            .residual
            .max(diagnostics.record.floor.unwrap_or(0.));
        if gradient {
            let mut next = packed;
            if packed != 0 {
                for axes in columns[packed..occupied].chunks(10) {
                    if point.first_block(ws, axes, &mut out, false).is_err() {
                        break;
                    }
                    next += axes.len();
                }
            }
            if next < columns.len() {
                let chart = StateChart::for_model(&mut ws.density, self).labelled::<f64, 2>(p);
                for &i in &columns[next..] {
                    match point.sweep(|axis, _| f64::from(axis == i), chart, i < physical, true) {
                        Ok(first) => out.record_gradient(i, first),
                        Err(Failure::Unavailable { cause, .. })
                            if thermal && i >= 2 && n[i - 2] == 0. =>
                        {
                            if let Columns::Thermal(status) = &mut selection {
                                status[i - 2] = crate::state::insertion_status(&cause);
                            }
                        }
                        Err(e) => return Err(e),
                    }
                    ws.counters.forward += 1;
                }
            }
            ws.counters.maximum_energy_order = ws.counters.maximum_energy_order.max(1);
            if thermal {
                out.hessian = hessian(
                    &point,
                    &[0, 1],
                    false,
                    ws,
                    None,
                    Sites::EnergyOnly(center.as_ref()),
                )?;
                out.volume_second_derivative = out.hessian[width + 1];
            }
        } else {
            // Zero amounts have directional support checks. Association owns
            // the reduced balanced-binary tangent on both packed and labelled charts.
            if state && width == physical && (occupied_state || !n.contains(&0.)) {
                let chart = StateChart::for_model(&mut ws.density, self);
                match chart.data.get_or_insert_with(|| match n.len() {
                    1 => StateData::Pure(Box::new(Packed::new(p))),
                    2 => StateData::Binary(Box::new(Packed::new(p))),
                    _ => StateData::Mixture(Box::new(Packed::new(p))),
                }) {
                    StateData::Pure(c) => c.evaluate(&point, &columns[2..], &mut out)?,
                    StateData::Binary(c) => c.evaluate(&point, &columns[2..], &mut out)?,
                    StateData::Mixture(c) => c.evaluate(&point, &columns[2..], &mut out)?,
                };
                ws.counters.forward += (columns.len() - 2).div_ceil(3);
                ws.counters.maximum_energy_order = ws.counters.maximum_energy_order.max(2);
                ws.counters.hessian_calls += 1;
            } else {
                let sites = if phase && point.phase_energy_only(&columns) {
                    Sites::EnergyOnly(None)
                } else {
                    Sites::Full
                };
                out.hessian = hessian(&point, &columns, state, ws, Some(&mut out), sites)?;
            }

            out.volume_second_derivative = out.hessian[width + 1];
        }
        if stationary {
            // Restricted states estimate uncertainty on occupied columns,
            // before supplementing the reported insertion gradients.
            let restricted = matches!(&selection, Columns::Thermal(status)
                if status.iter().any(|&s| s != Status::Available));
            for &i in &columns {
                if restricted && i >= 2 && n[i - 2] == 0. {
                    continue;
                }
                let mut sensitivity = 0.;
                for (site, &fraction) in out.site_fractions.iter().enumerate() {
                    sensitivity += out.site_sensitivity[site * width + i].abs()
                        * n[p.fixed.site_component[site] as usize]
                        * f64::from(p.fixed.site_multiplicity[site])
                        / fraction;
                }
                out.gradient_floor = out.gradient_floor.max(sensitivity * defect);
            }
        }
        if deferred {
            out.completion = Some(Completion {
                owner: self.identity(),
                t,
                v,
                amounts: n.to_vec(),
                columns,
                center,
            });
        }
        Ok(out)
    }
    pub fn complete_phase_hessian(&self, result: &mut HelmholtzDerivatives) -> Result<(), Failure> {
        let mismatch = || invalid("phase Hessian completion model or point mismatch");
        let c = result.completion.as_ref().ok_or_else(mismatch)?;
        let point = Point::new(self, c.t, c.v, &c.amounts);
        if !self.identity().ptr_eq(&c.owner)
            || !result.hessian.is_empty()
            || result.site_fractions.len() != self.parameters().site_count()
            || result.gradient.len() != point.width()
        {
            return Err(mismatch());
        }
        result.hessian = with_workspace(self, |ws| {
            hessian(
                &point,
                &c.columns,
                false,
                ws,
                None,
                if point.phase_energy_only(&c.columns) {
                    Sites::EnergyOnly(c.center.as_ref())
                } else {
                    Sites::Full
                },
            )
        })?;
        result.volume_second_derivative = result.hessian[point.width() + 1];
        result.completion = None;
        Ok(())
    }
    pub fn isothermal<B: SiteBase>(
        &self,
        t: B,
        v: B,
        n: &[B],
    ) -> Result<HelmholtzDerivatives<B>, Failure> {
        with_workspace(self, |ws| self.isothermal_in(ws, t, v, n))
    }
    pub fn isothermal_in<B: SiteBase>(
        &self,
        ws: &mut Workspace,
        t: B,
        v: B,
        n: &[B],
    ) -> Result<HelmholtzDerivatives<B>, Failure> {
        let amounts = n
            .iter()
            .map(|v| v.binary())
            .collect::<Result<Vec<_>, _>>()?;
        self.validate_point(t.binary()?, v.binary()?, &amounts)?;
        let point = Point::new(self, t, v, n);
        let width = point.width();
        let mut out = HelmholtzDerivatives {
            gradient: vec![B::ZERO; width],
            hessian: vec![B::ZERO; width * width],
            site_sensitivity: vec![B::ZERO; width * self.parameters().site_count()],
            ..Default::default()
        };
        let chart =
            StateChart::for_model(&mut ws.density, self).labelled::<B, 4>(self.parameters());
        let mut columns = vec![1];
        let f = &self.parameters().fixed;
        let charged = amounts
            .iter()
            .zip(&f.charge_number)
            .any(|(&a, &z)| a > 0. && z != 0);
        for (i, &a) in amounts.iter().enumerate() {
            if a == 0.
                && f.charge_number[i] != 0
                && (!charged
                    || f.cation_mixing.iter().any(|r| {
                        r.kernel == epcsaft_core::parameters::IonMixingKernel::Legacy
                            && r.dry(&amounts)
                            && r.participants[1..3].contains(&(i as i32))
                    }))
            {
                continue;
            }
            columns.push(i + 2);
        }
        // Seed a relative volume change so the implicit site equations
        // see comparable volume and composition perturbations.
        // Binary64 must still agree bit for bit with deferred completion.
        let wide = B::EPSILON < B::from_f64(f64::EPSILON);
        let scale = |axis| if wide && axis == 1 { v } else { B::ONE };
        for (k, &i) in columns.iter().enumerate() {
            for &j in &columns[..=k] {
                let terms = point.sweep(
                    |axis, bit| {
                        if axis == [i, j][bit] {
                            scale(axis)
                        } else {
                            B::ZERO
                        }
                    },
                    chart,
                    true,
                    i == j,
                )?;
                if i == j {
                    out.value = terms.residual.center();
                    out.gradient[i] = terms.residual.lanes()[1] / scale(i);
                    out.site_fractions = terms.site_fraction.iter().map(|v| v.center()).collect();
                    for (site, fraction) in terms.site_fraction.iter().enumerate() {
                        out.site_sensitivity[site * width + i] = fraction.lanes()[1] / scale(i);
                    }
                }
                out.hessian[i * width + j] = terms.residual.mixed() / (scale(i) * scale(j));
                out.hessian[j * width + i] = out.hessian[i * width + j];
                ws.counters.forward += 1;
            }
        }

        ws.counters.hessian_calls += 1;
        ws.counters.maximum_energy_order = ws.counters.maximum_energy_order.max(2);
        out.volume_second_derivative = out.hessian[width + 1];
        Ok(out)
    }
    pub fn pure_isothermal<B: SiteBase>(
        &self,
        t: B,
        v: B,
        n: B,
    ) -> Result<PureIsothermalValues<B>, Failure> {
        let p = self.parameters();
        require(
            p.component_count() == 1 && !p.fixed.ideal_gas && p.fixed.charge_number[0] == 0,
            "pure isothermal projection requires one neutral nonideal component",
        )?;
        with_workspace(self, |ws| {
            self.validate_point(t.binary()?, v.binary()?, &[n.binary()?])?;
            let amounts = [n];
            let point = Point::new(self, t, v, &amounts);
            let width = point.width();
            let chart = StateChart::for_model(&mut ws.density, self).labelled::<B, 4>(p);
            let terms = point.second(1, 1, chart, false)?;
            let e = terms.residual;
            let mut derivative = HelmholtzDerivatives {
                value: e.center(),
                gradient: vec![B::ZERO; width],
                hessian: vec![B::ZERO; width * width],
                volume_second_derivative: e.mixed(),
                site_fractions: terms.site_fraction.iter().map(|s| s.center()).collect(),
                ..Default::default()
            };
            let dv = e.lanes()[1];
            let dn = (e.center() - v * dv) / n;
            derivative.gradient[1] = dv;
            derivative.gradient[2] = dn;
            derivative.hessian[width + 1] = e.mixed();
            derivative.hessian[width + 2] = -v * e.mixed() / n;
            derivative.hessian[2 * width + 1] = derivative.hessian[width + 2];
            derivative.hessian[2 * width + 2] = -v * derivative.hessian[width + 2] / n;
            let rho = n / v;
            let rt = B::from_f64(R) * t;
            ws.counters.forward += 1;
            ws.counters.hessian_calls += 1;
            ws.counters.maximum_energy_order = ws.counters.maximum_energy_order.max(2);
            Ok(PureIsothermalValues {
                derivative,
                pressure: rt * (rho - dv),
                pressure_density_derivative: rt * (B::ONE + v * v * e.mixed() / n),
                chemical_potential_over_rt: rho.log() + dn,
            })
        })
    }
    /// One labelled contraction in the complete physical and active chart.
    pub fn residual_contraction<B: SiteBase>(
        &self,
        t: B,
        v: B,
        n: &[B],
        directions: &[&[B]],
    ) -> Result<B, Failure> {
        with_workspace(self, |ws| {
            let point = Point::new(self, t, v, n);
            let amounts = n
                .iter()
                .map(|v| v.binary())
                .collect::<Result<Vec<_>, _>>()?;
            self.validate_point(t.binary()?, v.binary()?, &amounts)?;
            require(
                directions
                    .iter()
                    .all(|d| d.len() == point.width() && d.iter().all(|x| x.is_finite())),
                "invalid energy direction",
            )?;
            let seed = |i: usize, j: usize| directions[j][i];
            let fixed = directions
                .iter()
                .all(|d| d[n.len() + 2..].iter().all(|&v| v == B::ZERO));
            macro_rules! sweep {
                ($width:literal) => {{
                    let chart = StateChart::for_model(&mut ws.density, self)
                        .labelled::<B, $width>(self.parameters());
                    point.sweep(seed, chart, fixed, false)?.residual.mixed()
                }};
            }
            let value = match directions.len() {
                1 => sweep!(2),
                2 => sweep!(4),
                3 => sweep!(8),
                4 => sweep!(16),
                5 => sweep!(32),
                _ => return Err(Failure::Shape("energy direction count")),
            };
            ws.counters.forward += 1;
            ws.counters.directional_paths += 1;
            ws.counters.maximum_energy_order =
                ws.counters.maximum_energy_order.max(directions.len());
            Ok(value)
        })
    }
}
impl HelmholtzDerivatives {
    fn record_columns<S: Lanes<Real = f64>>(&mut self, axes: &[usize], terms: &Terms<S>) {
        for (i, &axis) in axes.iter().enumerate() {
            let lane = S::first_lane(i);
            self.gradient[axis] = terms.residual.get(lane);
            for (site, fraction) in terms.site_fraction.iter().enumerate() {
                self.site_sensitivity[site * self.gradient.len() + axis] = fraction.get(lane);
            }
        }
    }
    fn record_gradient<const N: usize>(&mut self, i: usize, terms: &Terms<Jet<f64, N>>) {
        self.gradient[i] = terms.residual.lanes()[1];
        for (site, fraction) in terms.site_fraction.iter().enumerate() {
            self.site_sensitivity[site * self.gradient.len() + i] = fraction.lanes()[1];
        }
    }
}
fn hessian(
    point: &Point<'_, f64>,
    columns: &[usize],
    state: bool,
    ws: &mut Workspace,
    gradients: Option<&mut HelmholtzDerivatives>,
    sites: Sites<'_>,
) -> Result<Vec<f64>, Failure> {
    // Keep labelled directions for active parameters and zero-amount
    // insertions. Their support can depend on the individual label pair.
    if !state
        && !columns.is_empty()
        && columns
            .iter()
            .all(|&i| i < 2 || point.n.get(i - 2).is_some_and(|&n| n > 0.))
    {
        let chart = StateChart::for_model(&mut ws.density, point.model);
        let mut result = vec![0.; point.width() * point.width()];
        macro_rules! packed {
            ($slot:ident) => {
                chart
                    .$slot
                    .get_or_insert_with(|| Box::new(Packed::new(point.model.parameters())))
                    .full(point, columns, &mut result, gradients, sites)?
            };
        }
        ws.counters.forward += match columns.len() {
            2 if gradients.is_none() && columns == [0, 1] => packed!(two),
            ..=3 => packed!(three),
            4..=5 => packed!(five),
            6 => packed!(six),
            7 => packed!(seven),
            _ => packed!(ten),
        };
        ws.counters.maximum_energy_order = ws.counters.maximum_energy_order.max(2);
        ws.counters.hessian_calls += 1;
        return Ok(result);
    }
    labelled_hessian(point, columns, state, ws, gradients)
}
fn labelled_hessian(
    point: &Point<'_, f64>,
    columns: &[usize],
    state: bool,
    ws: &mut Workspace,
    mut gradients: Option<&mut HelmholtzDerivatives>,
) -> Result<Vec<f64>, Failure> {
    let width = point.width();
    let chart = StateChart::for_model(&mut ws.density, point.model)
        .labelled::<f64, 4>(point.model.parameters());

    let mut result = vec![0.; width * width];
    let amount = |i: usize| (2..point.n.len() + 2).contains(&i);
    for (k, &i) in columns.iter().enumerate() {
        for &j in &columns[..=k] {
            if state && amount(i) && amount(j) {
                continue;
            }
            let terms = point.second(i, j, chart, j == columns[0] && gradients.is_some())?;
            // The first label of each row already carries the corresponding
            // gradient and site sensitivities, even for a partial state Hessian.
            if j == columns[0]
                && let Some(out) = &mut gradients
            {
                out.record_gradient(i, terms);
            }
            let v = terms.residual.mixed();
            result[i * width + j] = v;
            result[j * width + i] = v;
            ws.counters.forward += 1;
        }
    }
    ws.counters.maximum_energy_order = ws.counters.maximum_energy_order.max(2);
    ws.counters.hessian_calls += 1;
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::{ParameterDocument, ParameterEntry, build_parameters};
    fn document(count: usize, association: bool) -> ParameterDocument {
        let mut document = ParameterDocument {
            component_ids: (0..count).map(|i| format!("c{i}")).collect(),
            base_choice: "pc-saft".into(),
            association_choice: "none".into(),
            electrolyte_choice: "none".into(),
            permittivity_choice: "none".into(),
            polar_choice: "none".into(),
            ..Default::default()
        };
        if count == 2 {
            document.polar_choice = "dipole-quadrupole".into();
            document.dipole_chain_policy = Some("cap-mixed-at-two".into());
        }
        for i in 0..count {
            for (field, magnitude, unit) in [
                ("charge_number", 0., "elementary-charge"),
                ("molar_mass", 18., "gram / mole"),
                ("segment_count", 1.5, "dimensionless"),
                ("sigma_constant", 3. + i as f64 / 10., "angstrom"),
                ("dispersion_energy_over_k", 180., "kelvin"),
            ]
            .into_iter()
            .chain(
                [
                    ("dipole_moment", 1.1, "debye"),
                    ("dipole_count", 1., "dimensionless"),
                    ("quadrupole_moment", 2.2, "debye * angstrom"),
                    ("quadrupole_count", 1., "dimensionless"),
                ]
                .into_iter()
                .filter(|_| count == 2),
            ) {
                document.entries.push(ParameterEntry {
                    field: field.into(),
                    identity: format!("{field}/{i}"),
                    magnitude,
                    unit: unit.into(),
                    index: vec![i],
                });
            }
            for j in 0..i {
                document.entries.push(ParameterEntry {
                    field: "k_ij".into(),
                    identity: format!("k/{i}/{j}"),
                    magnitude: 0.04,
                    unit: "dimensionless".into(),
                    index: vec![i, j],
                });
            }
        }
        if association {
            document.association_choice = "general-site".into();
            document.site_component = vec![0, 0, 1, 1];
            document.site_multiplicity = vec![1; 4];
            for (i, j) in [(0, 1), (0, 3), (1, 2), (2, 3)] {
                for (field, magnitude, unit) in [
                    ("association_energy_over_k", 2000., "kelvin"),
                    ("association_volume", 0.04, "dimensionless"),
                ] {
                    document.entries.push(ParameterEntry {
                        field: field.into(),
                        identity: format!("{field}/{i}/{j}"),
                        magnitude,
                        unit: unit.into(),
                        index: vec![i, j],
                    });
                }
            }
        }
        document
    }

    fn labelled_column(point: &Point<'_, f64>, axis: usize) -> Result<Terms<Jet<f64, 2>>, Failure> {
        let seed = |i, v| Jet::seed(v, &[f64::from(i == axis)]);
        let state = State::new(
            seed(0, point.t),
            seed(1, point.v),
            point
                .n
                .iter()
                .enumerate()
                .map(|(i, &a)| seed(i + 2, a))
                .collect(),
        );
        let theta = point
            .theta
            .iter()
            .enumerate()
            .map(|(i, &x)| seed(i + 2 + point.n.len(), x))
            .collect::<Vec<_>>();
        let p = lift(
            point.model.parameters(),
            point.model.active_parameters(),
            &theta,
        );
        let mut work = Scratch::default();
        point.configure(&mut work);
        energy(&state, &p, &mut work)
    }

    fn compare_columns(
        model: &HelmholtzModel,
        n: &[f64],
        order: DerivativeOrder,
        axes: &[usize],
        sweeps: usize,
    ) -> HelmholtzDerivatives {
        let point = Point::new(model, 315., 0.001, n);
        let before = model.counters();
        let out = model.evaluate(point.t, point.v, n, order).unwrap();
        let after = model.counters();
        assert_eq!(after.forward - before.forward, sweeps);
        assert_eq!(after.hessian_calls, before.hessian_calls);
        assert!(out.hessian.is_empty());
        let scalar = model.evaluate(point.t, point.v, n, Value).unwrap();
        assert_eq!(out.value, scalar.value);
        assert_eq!(out.site_fractions, scalar.site_fractions);
        for axis in 0..point.width() {
            let terms = labelled_column(&point, axis).unwrap();
            let expected = |j: Jet<f64, 2>| if axes.contains(&axis) { j.mixed() } else { 0. };
            assert_eq!(out.gradient[axis], expected(terms.residual), "axis {axis}");
            for (site, &fraction) in terms.site_fraction.iter().enumerate() {
                assert_eq!(
                    out.site_sensitivity[site * point.width() + axis],
                    expected(fraction),
                    "site {site}, axis {axis}"
                );
            }
        }
        out
    }

    #[test]
    fn first_blocks_match_independent_labels_on_changing_support() {
        use crate::{ActiveParameter, ParameterFamily};
        let model = document(10, true)
            .model(
                vec![ActiveParameter {
                    family: ParameterFamily::SigmaConstant,
                    indices: vec![0],
                }],
                None,
                Default::default(),
                None,
            )
            .unwrap();
        // Eleven physical axes exercise a ten-axis block and a one-axis tail.
        for count in [10, 2, 3, 4, 5, 6, 9, 1, 10] {
            let mut n = [0.; 10];
            n[..count].fill(1. / count as f64);
            if count > 1 {
                n[count - 1] = 1e-24;
            }
            for (start, order) in [(1, IsothermalPhaseGradient), (0, PhaseGradient)] {
                let axes = (start..count + 2).collect::<Vec<_>>();
                compare_columns(&model, &n, order, &axes, axes.len().div_ceil(10));
            }
        }
        let n = [0.1; 10];
        compare_columns(
            &model,
            &n,
            FixedParameterGradient,
            &(0..12).collect::<Vec<_>>(),
            2,
        );
        compare_columns(&model, &n, Gradient, &(0..13).collect::<Vec<_>>(), 3);
        compare_columns(
            &model,
            &n,
            PhaseParameterGradient,
            &(0..13).collect::<Vec<_>>(),
            3,
        );
    }

    #[test]
    fn labelled_parameter_seeds_do_not_leak_after_a_refusal() {
        use crate::{ActiveParameter, ParameterFamily};
        let model = document(3, false)
            .model(
                vec![ActiveParameter {
                    family: ParameterFamily::SigmaConstant,
                    indices: vec![0],
                }],
                None,
                Default::default(),
                None,
            )
            .unwrap();
        let mut chart = Chart::<Jet<f64, 2>>::new(model.parameters());
        let n = [0.2, 0.3, 0.5];
        let point = Point::new(&model, 315., 0.001, &n);
        let seed = |axis, _| f64::from(axis == 5);
        let expect = labelled_column(&point, 5).unwrap();
        let result = point.sweep(seed, &mut chart, false, true).unwrap();
        assert_eq!(result.residual.lanes(), expect.residual.lanes());
        let refused = Point::new(&model, 315., 1e-12, &n);
        assert!(refused.sweep(seed, &mut chart, false, true).is_err());
        let state = point
            .sweep(|axis, _| f64::from(axis == 1), &mut chart, true, true)
            .unwrap();
        assert_eq!(
            state.residual.lanes(),
            labelled_column(&point, 1).unwrap().residual.lanes()
        );
    }

    #[test]
    fn fixed_thermal_state_matches_derived_state_across_salt_supports() {
        use crate::{PartialHeatCapacities::Omit, density::DensityBranch::Liquid};
        use epcsaft_core::parameters::{ElectrolyteForm, IonicDispersion, PermittivityForm};
        let mut p = build_parameters(&document(5, true)).unwrap();
        let f = Arc::make_mut(&mut p.fixed);
        f.charge_number = vec![0, 1, 1, 1, -1];
        f.relative_permittivity = vec![78., 0., 0., 0., 0.];
        f.electrolyte_form = ElectrolyteForm::Screening.into();
        f.permittivity_form = PermittivityForm::IonSuppression.into();
        f.ionic_dispersion = IonicDispersion::AllIonPairs.into();
        p.packing_diameter_angstrom = vec![0., 2.5, 2.4, 2.7, 2.8];
        p.screening_diameter_angstrom = p.packing_diameter_angstrom.clone();
        p.ion_suppression_coefficient = vec![0.; 5];
        let model = HelmholtzModel::new(p, vec![]).unwrap();
        let mut ws = Box::<Workspace>::default();
        for x in [
            [0.94, 0.01, 0.01, 0.01, 0.03],
            [0.96, 0., 0.02, 0., 0.02],
            [0.94, 0.01, 0., 0.02, 0.03],
            [1., 0., 0., 0., 0.],
        ] {
            let close = |ws: &mut Workspace, derived| {
                model
                    .closed_state(ws, 315., 1e5, &x, Liquid, None, derived, true, Omit)
                    .unwrap()
            };
            ws.counters = Default::default();
            let (a, ar) = close(&mut ws, false);
            assert_eq!(ws.counters.forward, 2 * ws.counters.hessian_calls);
            let tv = ws
                .density
                .state_chart
                .as_ref()
                .unwrap()
                .two
                .as_ref()
                .unwrap();
            assert!(tv.work.association.diagnostics.reused_center);
            let ordinary = model.state(315., a.molar_density, &x, false, Omit).unwrap();
            assert_eq!(
                ordinary.component_property_status,
                a.component_property_status
            );
            assert_eq!(ordinary.residual_helmholtz, a.residual_helmholtz);
            assert_eq!(
                ordinary.pressure_density_derivative,
                a.pressure_density_derivative
            );
            let (b, br) = close(&mut ws, true);
            macro_rules! same {
                ($($field:ident),* $(,)?) => {
                    $(assert_eq!(a.$field, b.$field, "{} at {x:?}", stringify!($field));)*
                }
            }
            same!(
                temperature,
                requested_pressure,
                composition,
                hard_chain,
                dispersion,
                association,
                debye_huckel,
                msa,
                born,
                dipolar,
                cation_mixing,
                bulk_relative_permittivity,
                residual_helmholtz,
                compressibility_factor,
                pressure,
                total_helmholtz,
                total_gibbs,
                residual_gibbs,
                molar_mass,
                component_property_status,
                thermochemistry_status,
                molar_density,
                log_fugacity_parameter_derivative,
                density_parameter_derivative,
                permittivity_parameter_derivative,
                site_fractions,
                pathway_weight,
                density_convergence,
                density_branch,
                requested_density_branch,
                stable_root_count,
                first_numerical_failure,
                rank_records,
                thermal_refusal,
            );
            // A first-order hard-chain sweep uses the direct contact
            // expression, while the packed second-order sweep contracts
            // its derivatives. Apply ADR 0020 to the smooth results.
            let close_value = |u: f64, v: f64| {
                assert!(
                    (u - v).abs() <= 1e-12 * u.abs().max(v.abs()),
                    "{u} vs {v} at {x:?}"
                );
            };
            let components = |u: &[Option<f64>], v: &[Option<f64>]| {
                assert_eq!(u.len(), v.len());
                for (&u, &v) in u.iter().zip(v) {
                    match (u, v) {
                        (Some(u), Some(v)) => close_value(u, v),
                        _ => assert_eq!(u, v),
                    }
                }
            };
            components(
                &a.residual_chemical_potential_over_rt,
                &b.residual_chemical_potential_over_rt,
            );
            components(&a.calorics, &b.calorics);
            for (u, v) in [
                (&a.log_fugacity_coefficient, &b.log_fugacity_coefficient),
                (&a.fugacity_coefficient, &b.fugacity_coefficient),
                (&a.fugacity, &b.fugacity),
            ] {
                components(u.as_ref().unwrap(), v.as_ref().unwrap());
            }
            close_value(a.pressure_density_derivative, b.pressure_density_derivative);
            assert_eq!(ar.convergence.floor, br.convergence.floor);
            assert_eq!(ar.convergence.stop, br.convergence.stop);
            assert_eq!(ar.convergence.residual, br.convergence.residual);
            assert_eq!(ar.convergence.evaluations, br.convergence.evaluations);
            assert_eq!(ar.branch, br.branch);
            assert_eq!(ar.pressure_replayed, br.pressure_replayed);
            assert_eq!(ar.first_numerical_failure, br.first_numerical_failure);
            assert_eq!(ar.rank_records.len(), br.rank_records.len());
            for (r, s) in ar.rank_records.iter().zip(&br.rank_records) {
                assert_eq!(
                    (&r.basis, r.dimension, r.rank, r.threshold),
                    (&s.basis, s.dimension, s.rank, s.threshold)
                );
            }
            assert!(a.closed_at(&model, 315., 1e5, &x));
            assert!(a.calorics[8].is_some() && a.calorics[9].is_some());
            assert!(a.partial_molar_volume.is_none() && b.partial_molar_volume.is_some());
            assert!(
                b.unavailable_properties
                    .starts_with(&a.unavailable_properties)
            );
        }
    }

    #[test]
    fn center_failure_precedes_an_unavailable_ionic_insertion() {
        let mut d = document(3, false);
        d.electrolyte_choice = "fully-dissociated-debye-huckel".into();
        d.ionic_dispersion_choice = "all-ion-pairs".into();
        d.permittivity_choice = "ion-specific-suppression".into();
        d.entries
            .retain(|e| e.field != "molar_mass" || e.index == [0]);
        for e in &mut d.entries {
            if e.field == "charge_number" {
                e.magnitude = [0., 1., -1.][e.index[0]];
            }
        }
        for (i, field, magnitude, unit) in [(0, "relative_permittivity", 78., "dimensionless")]
            .into_iter()
            .chain([1, 2].into_iter().flat_map(|i| {
                [
                    (i, "packing_diameter", 2.6, "angstrom"),
                    (i, "debye_huckel_diameter", 2.7, "angstrom"),
                    (i, "ion_suppression_coefficient", 1.7, "dimensionless"),
                ]
            }))
        {
            d.entries.push(ParameterEntry {
                field: field.into(),
                identity: format!("{field}/{i}"),
                index: vec![i],
                magnitude,
                unit: unit.into(),
            });
        }
        let model = d.model(vec![], None, Default::default(), None).unwrap();
        let n = [1., 0., 0.];
        for v in [1e-9, 0.001] {
            let point = Point::new(&model, 315., v, &n);
            let expected = (0..point.width())
                .find_map(|axis| labelled_column(&point, axis).err())
                .unwrap();
            if v == 1e-9 {
                assert!(matches!(expected, Failure::Domain(_)));
            } else {
                assert!(
                    matches!(expected,Failure::Unavailable{ref cause,..} if cause=="IonicInsertion")
                );
            }
            assert_eq!(
                model.evaluate(point.t, v, &n, Gradient).unwrap_err(),
                expected
            );
        }
    }
    #[test]
    fn pressure_path_reuses_the_site_center_and_counts_each_distinct_sweep() {
        use crate::actions::{PressureActionDirection, PropertyObservable::*};
        let model = document(3, true)
            .model(vec![], None, Default::default(), None)
            .unwrap();
        let x = [0.2, 0.3, 0.5];
        let root = model
            .pressure_center(315., 1e5, &x, crate::density::DensityBranch::Vapor, None)
            .unwrap();
        let d = PressureActionDirection {
            temperature: 1.,
            composition: vec![0.; 3],
            ..Default::default()
        };
        let before = model.counters();
        let result = model
            .pressure_actions_at_root(
                315.,
                1e5,
                &x,
                &[LogFugacityCoefficient, CompressibilityFactor],
                &[d],
                &root,
            )
            .unwrap();
        assert!(result.results.iter().all(|r| r.action.is_some()));
        // One volume partial before density correction, one replay, and
        // three insertions. Compressibility reuses the replayed volume partial.
        let after = model.counters();
        assert_eq!(after.directional_paths - before.directional_paths, 5);
        assert_eq!(after.forward - before.forward, 5);
        assert_eq!(
            after.maximum_energy_order,
            before.maximum_energy_order.max(2)
        );
        with_workspace(&model, |ws| {
            assert!(ws.second.association.diagnostics.reused_center);
            Ok(())
        })
        .unwrap();
    }

    #[test]
    fn lifted_parameters_replace_active_slots_and_shrink_on_rebinding() {
        use crate::{ActiveParameter, ParameterFamily::SigmaConstant, parameters::lift_into};
        let large = build_parameters(&document(3, true)).unwrap();
        let small = build_parameters(&document(1, false)).unwrap();
        let mut buffer = Parameters::<Jet<f64, 2>>::default();
        let active = [ActiveParameter {
            family: SigmaConstant,
            indices: vec![0],
        }];
        let seed = Jet::seed(3., &[1.]);
        lift_into(&large, &active, [seed].into_iter(), &mut buffer);
        assert_eq!(buffer.sigma_constant[0].lanes(), seed.lanes());
        let allocation = buffer.sigma_constant.as_ptr();
        assert!(!buffer.association_volume.is_empty());
        lift_into(&small, &[], std::iter::empty(), &mut buffer);
        assert!(Arc::ptr_eq(&buffer.fixed, &small.fixed));
        assert!(buffer.association_volume.is_empty());
        assert_eq!(buffer.sigma_constant.as_ptr(), allocation);
        assert_eq!(buffer.sigma_constant.len(), 1);
        assert_eq!(
            buffer.sigma_constant[0].lanes(),
            &[small.sigma_constant[0], 0.]
        );
        lift_into(&large, &[], std::iter::empty(), &mut buffer);
        assert!(Arc::ptr_eq(&buffer.fixed, &large.fixed));
        assert_eq!(buffer.sigma_constant[0].lanes()[1], 0.);
        assert_eq!(
            buffer.association_volume.len(),
            large.association_volume.len()
        );
    }

    #[test]
    fn stationary_actions_contract_sites_and_match_full_lifts() {
        let model = document(3, true)
            .model(vec![], None, Default::default(), None)
            .unwrap();
        let n = [0.2, 0.3, 0.5];
        let point = Point::new(&model, 315., 0.001, &n);
        let dt = vec![1., 0., 0., 0., 0.];
        let dv = vec![0., 0.001, 0., 0., 0.];
        for dirs in [
            [dt.clone(), dv.clone(), dt.clone()],
            [dv.clone(), dv.clone(), dv.clone()],
        ] {
            let action = model
                .residual_energy_action(point.t, point.v, &n, &dirs)
                .unwrap()
                .action
                .unwrap();
            with_workspace(&model, |ws| {
                let diagnostics = if dirs[0] == dirs[1] {
                    &ws.cubic.association.diagnostics
                } else {
                    &StateChart::for_model(&mut ws.density, &model)
                        .labelled::<f64, 8>(model.parameters())
                        .work
                        .association
                        .diagnostics
                };
                assert_eq!(diagnostics.available_order, 1);
                assert!(diagnostics.adjoint_residual.is_some());
                Ok(())
            })
            .unwrap();
            let mut full = Chart::<Jet<f64, 8>>::new(model.parameters());
            let expected = point
                .sweep(|i, j| dirs[j][i], &mut full, true, true)
                .unwrap()
                .residual
                .mixed();
            assert_eq!(full.work.association.diagnostics.available_order, 3);
            assert!(
                (action - expected).abs() < 1e-13 * expected.abs(),
                "{action} vs {expected}"
            );
        }
    }

    #[test]
    fn private_completion_reuses_only_the_matching_accepted_center() {
        let mut options = epcsaft_core::numerical_policy::SolverOptions::default();
        options.set(SolverOption::Association, 1e-5).unwrap();
        let doc = document(5, true);
        let model = doc.model(vec![], None, options, None).unwrap();
        let other = doc.model(vec![], None, Default::default(), None).unwrap();
        let n = [0.1, 0.2, 0.3, 0.25, 0.15];
        let axes = [1, 2, 3, 4, 5, 6];
        let mut result = compare_columns(&model, &n, IsothermalPhaseGradient, &axes, 1);
        let point = Point::new(&model, 315., 0.001, &n);
        let mut ws = Box::<Workspace>::default();
        let reference = labelled_hessian(&point, &axes, false, &mut ws, None).unwrap();
        let direct = model
            .evaluate_point(&mut ws, point.t, point.v, &n, IsothermalPhaseHessian)
            .unwrap();
        assert_eq!(direct.site_sensitivity, result.site_sensitivity);
        let intervening = model
            .evaluate(320., 0.002, &n, IsothermalPhaseGradient)
            .unwrap();
        assert!(other.complete_phase_hessian(&mut result).is_err());
        result.site_fractions.fill(f64::NAN);
        result.site_sensitivity.fill(f64::NAN);
        result.gradient.fill(f64::NAN);
        let mut mismatched = result.clone();
        mismatched.completion.as_mut().unwrap().center = intervening.completion.unwrap().center;
        for (mut phase, reused) in [(mismatched, false), (result, true)] {
            model.complete_phase_hessian(&mut phase).unwrap();
            with_workspace(&model, |ws| {
                let d = &ws
                    .density
                    .state_chart
                    .as_ref()
                    .unwrap()
                    .six
                    .as_ref()
                    .unwrap()
                    .work
                    .association
                    .diagnostics;
                assert_eq!(d.reused_center, reused);
                assert_eq!(d.reused_tangents, reused);
                assert_eq!(d.available_order, 1);
                assert_eq!(
                    d.record.criterion,
                    Some(model.solver_options().criterion(SolverOption::Association))
                );
                Ok(())
            })
            .unwrap();
            assert_eq!(direct.hessian, phase.hessian);
            for (&a, &b) in phase.hessian.iter().zip(&reference) {
                assert!((a - b).abs() <= 1e-12 * a.abs().max(b.abs()), "{a} vs {b}");
            }
        }
    }

    #[test]
    fn packed_hessians_match_labelled_pairs_across_model_changes() {
        let mut ws = Box::<Workspace>::default();
        for count in [4, 2, 1, 3, 5, 6, 9, 15] {
            let document = document(count, count == 2);
            let model = HelmholtzModel::new(build_parameters(&document).unwrap(), vec![]).unwrap();
            if count == 2 {
                assert!(matches!(model.evaluate(315., 0.001, &[1., 0.], Hessian),
                    Err(Failure::Unavailable { ref cause, .. }) if cause == "SupportChange"));
            }
            let n = vec![1. / count as f64; count];
            let full = model
                .evaluate_point(&mut ws, 315., 0.001, &n, Hessian)
                .unwrap();
            if count == 2 {
                assert_eq!(
                    ws.center.association.diagnostics.accepted.unwrap().strategy,
                    epcsaft_eos::association_plan::Strategy::BalancedBinary
                );
                let first = compare_columns(&model, &n, Gradient, &[0, 1, 2, 3], 1);
                assert_eq!(first.site_sensitivity, full.site_sensitivity);
            }
            let check = |ws: &mut Workspace, amounts: &[f64], axes: &[usize], actual: &[f64]| {
                let point = Point::new(&model, 315., 0.001, amounts);
                let expected = labelled_hessian(&point, axes, false, ws, None).unwrap();
                assert_eq!(actual, expected);
            };
            check(
                &mut ws,
                &n,
                &(0..count + 2).collect::<Vec<_>>(),
                &full.hessian,
            );
            if count > 2 {
                let mut x = n.clone();
                x[1] = 0.;
                let mut phase = model
                    .evaluate(315., 0.001, &x, IsothermalPhaseGradient)
                    .unwrap();
                let before = model.counters().forward;
                model.complete_phase_hessian(&mut phase).unwrap();
                if count <= 10 {
                    assert_eq!(model.counters().forward - before, 1);
                }
                check(
                    &mut ws,
                    &x,
                    &(1..count + 2).filter(|&i| i != 3).collect::<Vec<_>>(),
                    &phase.hessian,
                );
            }
            let state = model
                .evaluate_point(&mut ws, 315., 0.001, &n, StateHessian)
                .unwrap();
            assert_eq!(state.gradient, full.gradient);
            for (a, b) in state
                .hessian
                .chunks(count + 2)
                .zip(full.hessian.chunks(count + 2))
            {
                assert_eq!(a[..2], b[..2]);
            }
        }
    }
}
