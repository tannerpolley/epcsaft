//! Extensive residual Helmholtz energy A/(RT) [mol]. Coordinates are
//! temperature [K], volume [m³], amounts [mol], then active parameters.
use crate::{
    HelmholtzModel, Workspace,
    parameters::{invalid, lift, require},
    with_workspace,
};
use epcsaft_core::{
    Failure, Jet, Parameters, Scalar,
    convergence::{Convergence, NumericalRank},
    jet::StateJet,
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_eos::{
    State, Terms, Workspace as Scratch, association::SiteBase, charge_graph, energy,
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
    fn width(&self) -> usize {
        2 + self.n.len() + self.theta.len()
    }
    fn sweep<'w, const N: usize>(
        &self,
        seed: impl Fn(usize, usize) -> B,
        scratch: &'w mut Scratch<Jet<B, N>>,
        fixed: Option<&Parameters<Jet<B, N>>>,
    ) -> Result<&'w Terms<Jet<B, N>>, Failure> {
        let seeded = |i, value| {
            let mut lanes = [B::ZERO; N];
            lanes[0] = value;
            for j in 0..Jet::<B, N>::order() {
                lanes[1 << j] = seed(i, j);
            }
            Jet::from_lanes(lanes)
        };
        let s = State::new(
            seeded(0, self.t),
            seeded(1, self.v),
            self.n
                .iter()
                .enumerate()
                .map(|(i, &v)| seeded(i + 2, v))
                .collect(),
        );
        let lifted;
        let p = if let Some(fixed) = fixed {
            fixed
        } else {
            let theta = self
                .theta
                .iter()
                .enumerate()
                .map(|(i, &v)| seeded(i + 2 + self.n.len(), B::from_f64(v)))
                .collect::<Vec<_>>();
            lifted = lift(
                self.model.parameters(),
                self.model.active_parameters(),
                &theta,
            );
            &lifted
        };
        scratch.association.criterion = Some(
            self.model
                .solver_options()
                .criterion(epcsaft_core::numerical_policy::SolverOption::Association),
        );
        let terms = energy_ref(&s, p, scratch)?;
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
        scratch: &'w mut Scratch<Jet<B, 4>>,
        fixed: &Parameters<Jet<B, 4>>,
    ) -> Result<&'w Terms<Jet<B, 4>>, Failure> {
        self.sweep(
            |axis, bit| if axis == [i, j][bit] { B::ONE } else { B::ZERO },
            scratch,
            (i.max(j) < 2 + self.n.len()).then_some(fixed),
        )
    }
}
// The state workspace may also be supplied explicitly, including for a
// different model. Never reuse lifted constants across model identities.
pub(crate) struct StateChart {
    owner: Weak<()>,
    data: StateData,
}
enum StateData {
    Pure(Box<Packed<9>>),
    Binary(Box<Packed<12>>),
    Mixture(Box<Packed<15>>),
}
struct Packed<const N: usize> {
    parameters: Parameters<StateJet<f64, N>>,
    state: State<StateJet<f64, N>>,
    work: Scratch<StateJet<f64, N>>,
}
impl<const N: usize> Packed<N> {
    fn new(p: &Parameters) -> Self {
        Self {
            parameters: lift(p, &[], &[]),
            state: State::new(
                StateJet::ZERO,
                StateJet::ZERO,
                vec![StateJet::ZERO; p.component_count()],
            ),
            work: Scratch::default(),
        }
    }

    fn evaluate(
        &mut self,
        point: &Point<'_, f64>,
        amounts: &[usize],
        out: &mut HelmholtzDerivatives,
    ) -> Result<(), Failure> {
        let width = point.width();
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
        self.evaluate_columns(ws, t, v, n, order, false)
    }

    pub(crate) fn evaluate_columns(
        &self,
        ws: &mut Workspace,
        t: f64,
        v: f64,
        n: &[f64],
        order: DerivativeOrder,
        occupied_state: bool,
    ) -> Result<HelmholtzDerivatives, Failure> {
        self.validate_point(t, v, n)?;
        let p = self.parameters();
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
        let columns = (usize::from(isothermal)..if fixed { physical } else { width })
            .filter(|&i| {
                !(phase || matches!(order, PhaseParameterGradient | PhaseParameterHessian))
                    || !(2..physical).contains(&i)
                    || n[i - 2] > 0.
            })
            .collect::<Vec<_>>();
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
        ws.center.association.criterion = Some(
            self.solver_options()
                .criterion(epcsaft_core::numerical_policy::SolverOption::Association),
        );
        let center = energy(&State::new(t, v, n.to_vec()), p, &mut ws.center)?;
        ws.counters.forward += 1;
        let diagnostics = &ws.center.association.diagnostics;
        let mut out = HelmholtzDerivatives {
            value: center.residual,
            site_fractions: center.site_fraction,
            first_numerical_failure: diagnostics.first.clone(),
            rank_records: diagnostics.record.rank.iter().cloned().collect(),
            ..Default::default()
        };
        if !out.value.is_finite() {
            return Err(Failure::Arithmetic("nonfinite residual Helmholtz value"));
        }
        if order == Value {
            return Ok(out);
        }
        out.gradient.resize(width, 0.);
        out.site_sensitivity
            .resize(width * out.site_fractions.len(), 0.);
        let stationary = p.fixed.site_pathway.is_empty() && p.fixed.site_correction.is_empty();
        let defect = diagnostics
            .record
            .residual
            .max(diagnostics.record.floor.unwrap_or(0.));
        let second = !gradient || (deferred && !stationary);
        // A balanced binary center can solve its first-order tangent in
        // reduced coordinates. Preserve that arithmetic on the gradient chart.
        let reduced = diagnostics
            .accepted
            .is_some_and(|a| a.strategy == epcsaft_eos::association_plan::Strategy::BalancedBinary);
        if !second || reduced {
            let fixed = lift(self.parameters(), &[], &[]);
            for &i in &columns {
                let first = point.sweep(
                    |axis, _| f64::from(axis == i),
                    &mut ws.first,
                    (i < physical).then_some(&fixed),
                )?;
                out.record_gradient(i, first);
                ws.counters.forward += 1;
            }
            ws.counters.maximum_energy_order = ws.counters.maximum_energy_order.max(1);
        }
        if second {
            // Zero amounts have directional support checks. Balanced binary
            // association uses a reduced first-order tangent on the labelled chart.
            if state && !reduced && width == physical && (occupied_state || !n.contains(&0.)) {
                let owner = self.identity();
                let chart = &mut ws.density.state_chart;
                if chart.as_ref().is_none_or(|c| !c.owner.ptr_eq(&owner)) {
                    *chart = Some(StateChart {
                        owner,
                        data: match n.len() {
                            1 => StateData::Pure(Box::new(Packed::new(p))),
                            2 => StateData::Binary(Box::new(Packed::new(p))),
                            _ => StateData::Mixture(Box::new(Packed::new(p))),
                        },
                    });
                }
                match &mut chart.as_mut().unwrap().data {
                    StateData::Pure(c) => c.evaluate(&point, &columns[2..], &mut out)?,
                    StateData::Binary(c) => c.evaluate(&point, &columns[2..], &mut out)?,
                    StateData::Mixture(c) => c.evaluate(&point, &columns[2..], &mut out)?,
                };
                ws.counters.forward += (columns.len() - 2).div_ceil(3);
                ws.counters.maximum_energy_order = ws.counters.maximum_energy_order.max(2);
                ws.counters.hessian_calls += 1;
            } else {
                out.hessian = hessian(&point, &columns, state, ws, (!reduced).then_some(&mut out))?;
            }

            out.volume_second_derivative = out.hessian[width + 1];
        }
        if stationary {
            for &i in &columns {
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
        if deferred && stationary {
            out.completion = Some(Completion {
                owner: self.identity(),
                t,
                v,
                amounts: n.to_vec(),
                columns,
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
        result.hessian = with_workspace(self, |ws| hessian(&point, &c.columns, false, ws, None))?;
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
        let mut scratch: Scratch<Jet<B, 4>> = Scratch::default();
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
        let fixed = lift(self.parameters(), &[], &[]);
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
                    &mut scratch,
                    Some(&fixed),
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
            let mut scratch = Scratch::default();
            let terms = point.second(1, 1, &mut scratch, &lift(self.parameters(), &[], &[]))?;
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
            macro_rules! sweep {
                ($width:literal) => {
                    point
                        .sweep::<$width>(seed, &mut Scratch::default(), None)?
                        .residual
                        .mixed()
                };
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
    mut gradients: Option<&mut HelmholtzDerivatives>,
) -> Result<Vec<f64>, Failure> {
    let width = point.width();
    let fixed = lift(point.model.parameters(), &[], &[]);
    let mut result = vec![0.; width * width];
    let amount = |i: usize| (2..point.n.len() + 2).contains(&i);
    for (k, &i) in columns.iter().enumerate() {
        for &j in &columns[..=k] {
            if state && amount(i) && amount(j) {
                continue;
            }
            let terms = point.second(i, j, &mut ws.second, &fixed)?;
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
    #[test]
    fn state_blocks_match_full_hessian_across_model_changes() {
        use crate::surface::{ParameterDocument, ParameterEntry, build_parameters};
        let mut ws = Box::<Workspace>::default();
        for count in [4, 2, 1, 3, 5] {
            let mut document = ParameterDocument {
                component_ids: (0..count).map(|i| format!("c{i}")).collect(),
                base_choice: "pc-saft".into(),
                association_choice: "none".into(),
                electrolyte_choice: "none".into(),
                permittivity_choice: "none".into(),
                polar_choice: "none".into(),
                ..Default::default()
            };
            for i in 0..count {
                for (field, magnitude, unit) in [
                    ("charge_number", 0., "elementary-charge"),
                    ("molar_mass", 18., "gram / mole"),
                    ("segment_count", 1.5, "dimensionless"),
                    ("sigma_constant", 3. + i as f64 / 10., "angstrom"),
                    ("dispersion_energy_over_k", 180., "kelvin"),
                ] {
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
            let model = HelmholtzModel::new(build_parameters(&document).unwrap(), vec![]).unwrap();
            let n = vec![1. / count as f64; count];
            let full = model.evaluate(315., 0.001, &n, Hessian).unwrap();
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
