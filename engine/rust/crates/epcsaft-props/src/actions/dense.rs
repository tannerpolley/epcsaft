//! Dense projections of labelled first and second property actions.
use super::*;
use epcsaft_core::identity::exact_zero_dot;
#[derive(Clone, Debug)]
pub struct DensePropertyActions<D> {
    pub axes: Vec<D>,
    pub jacobian: Vec<Vec<PropertyActionResult>>,
    pub hessian: Vec<Vec<Vec<PropertyActionResult>>>,
    pub units: Vec<&'static str>,
    pub formal_ionic: bool,
}
pub type DensePressureActions = DensePropertyActions<PressureActionDirection>;
pub type DenseDensityActions = DensePropertyActions<DensityActionDirection>;
#[derive(Clone, Debug, Default)]
pub struct ThermodynamicFactor {
    pub axes: Vec<usize>,
    pub dependent: Vec<usize>,
    pub basis: &'static str,
    pub chart: Vec<Vec<f64>>,
    pub eos_gauge_rows: Vec<Vec<Option<f64>>>,
    pub row_status: Vec<Vec<PropertyActionStatus>>,
    pub gamma: Vec<Vec<Option<f64>>>,
    pub neutral_actions: Vec<Vec<Option<f64>>>,
    pub neutral_status: Vec<Vec<PropertyActionStatus>>,
}

pub(super) fn unit(o: PropertyObservable) -> &'static str {
    match o {
        o if (o as usize) < 15 => {
            if o.kind() < 2 {
                "J/mol"
            } else {
                "J/(mol*K)"
            }
        }
        MolarVolumeTemperatureDerivative => "m^3/(mol*K)",
        MolarVolumePressureDerivative => "m^3/(mol*Pa)",
        Pressure => "Pa",
        IsothermalCompressibility => "1/Pa",
        IsobaricExpansivity => "1/K",
        SpeedOfSound => "m/s",
        JouleThomsonCoefficient => "K/Pa",
        TotalGibbs => "J/mol",
        LogFugacityCoefficient | CompressibilityFactor | BulkRelativePermittivity => "1",
        Viscosity => "Pa*s",
        ThermalConductivity => "W/(m*K)",
        SelfDiffusion | MaxwellStefanDiffusion => "m^2/s",
        IndependentIonConductivity => "S/m",
        _ => unreachable!("caloric observables"),
    }
}
fn dense<D: Clone>(
    axes: &[D],
    hessian: bool,
    eval: impl Fn(&[D]) -> Result<PropertyActionBatch, Failure>,
) -> Result<DensePropertyActions<D>, Failure> {
    let n = axes.len();
    require(n > 0, "empty axes")?;
    let mut out = DensePropertyActions {
        axes: axes.to_vec(),
        jacobian: vec![],
        hessian: vec![],
        units: vec![],
        formal_ionic: false,
    };
    for (a, axis) in axes.iter().enumerate() {
        let first = eval(std::slice::from_ref(axis))?;
        if a == 0 {
            for row in &first.results {
                out.units.push(row.unit);
                out.jacobian.push(vec![]);
                if hessian {
                    out.hessian.push(vec![vec![row.clone(); n]; n])
                }
            }
        }
        for (i, row) in first.results.into_iter().enumerate() {
            out.jacobian[i].push(row)
        }
        if hessian {
            for (b, other) in axes[..=a].iter().enumerate() {
                for (i, row) in eval(&[axis.clone(), other.clone()])?
                    .results
                    .into_iter()
                    .enumerate()
                {
                    out.hessian[i][a][b] = row.clone();
                    out.hessian[i][b][a] = row;
                }
            }
        }
    }
    Ok(out)
}
impl HelmholtzModel {
    pub fn density_derivatives(
        &self,
        t: f64,
        rho: f64,
        x: &[f64],
        obs: &[PropertyObservable],
        axes: &[DensityActionDirection],
        hessian: bool,
    ) -> Result<DenseDensityActions, Failure> {
        dense(axes, hessian, |d| self.density_actions(t, rho, x, obs, d))
    }
    #[allow(clippy::too_many_arguments)]
    pub fn pressure_derivatives(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        branch: DensityBranch,
        obs: &[PropertyObservable],
        axes: &[PressureActionDirection],
        hessian: bool,
    ) -> Result<DensePressureActions, Failure> {
        self.validate_actions(t, p, x, obs, axes, false)?;
        let root = self.pressure_center(t, p, x, branch, None);
        dense(axes, hessian, |d| Ok(self.resolved(t, p, x, obs, d, &root)))
    }
    pub fn log_fugacity_amount_jacobian(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        branch: DensityBranch,
        amount: f64,
    ) -> Result<DensePressureActions, Failure> {
        self.amount_jacobian(t, p, x, branch, amount, false)
    }
    fn amount_jacobian(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        branch: DensityBranch,
        amount: f64,
        snapshot: bool,
    ) -> Result<DensePressureActions, Failure> {
        require(positive(amount), "phase amount")?;
        let obs = [LogFugacityCoefficient];
        self.validate_electroneutrality(x)?;
        let mut root = self.pressure_center(t, p, x, branch, None);
        if snapshot
            && let Ok(q) = &root
            && let Some(e) = q.density_loop.snapshot_refusal(
                q.branch,
                q.molar_density,
                branch,
                self.parameters(),
                x,
            )
        {
            root = Err(Failure::Domain(e).into())
        }
        let axes = (0..x.len())
            .map(|j| PressureActionDirection {
                composition: x
                    .iter()
                    .enumerate()
                    .map(|(i, v)| (f64::from(i == j) - v) / amount)
                    .collect(),
                ..Default::default()
            })
            .collect::<Vec<_>>();
        self.validate_actions(t, p, x, &obs, &axes, true)?;
        let mut out = dense(&axes, false, |d| Ok(self.resolved(t, p, x, &obs, d, &root)))?;
        out.units.fill("1/mol");
        out.formal_ionic = self
            .parameters()
            .fixed
            .charge_number
            .iter()
            .any(|&z| z != 0);
        Ok(out)
    }
    #[allow(clippy::too_many_arguments)]
    pub fn thermodynamic_factor(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        branch: DensityBranch,
        amount: f64,
        dependent: &[usize],
        combinations: &[Vec<f64>],
    ) -> Result<ThermodynamicFactor, Failure> {
        self.validate_electroneutrality(x)?;
        let n = x.len();
        let formal = dependent.len() == 1;
        let z = self
            .parameters()
            .fixed
            .charge_number
            .iter()
            .map(|&a| f64::from(a))
            .collect::<Vec<_>>();
        require(
            x.iter().all(|&a| a > 0.)
                && (formal || dependent.len() == 2)
                && dependent.len() < n
                && dependent.iter().all(|&i| i < n)
                && (formal || z[dependent[0]] != z[dependent[1]]),
            "factor support or dependent charges",
        )?;
        for v in combinations {
            require(
                v.len() == n && exact_zero_dot(v, &z)?,
                "neutral combination",
            )?
        }
        let m = self.amount_jacobian(t, p, x, branch, amount, true)?;
        require(
            !formal || !m.formal_ionic || combinations.is_empty(),
            "ionic combination requires neutral chart",
        )?;
        let mut out = ThermodynamicFactor {
            dependent: dependent.to_vec(),
            basis: if formal {
                "fixed T,P mole fraction, normalization only, EOS single-ion gauge"
            } else {
                "fixed T,P mole fraction, charge neutral, EOS single-ion gauge"
            },
            chart: vec![vec![]; n],
            eos_gauge_rows: vec![vec![]; n],
            row_status: vec![vec![]; n],
            neutral_actions: vec![vec![]; combinations.len()],
            neutral_status: vec![vec![]; combinations.len()],
            ..Default::default()
        };
        for j in (0..n).filter(|i| !dependent.contains(i)) {
            out.axes.push(j);
            let mut b = vec![0.; n];
            b[j] = 1.;
            let a = dependent[0];
            b[a] = -1.;
            if !formal {
                let e = dependent[1];
                b[a] = (z[e] - z[j]) / (z[a] - z[e]);
                b[e] = -1. - b[a]
            }
            let mut d = vec![0.; n];
            for i in 0..n {
                out.chart[i].push(b[i]);
                d[i] = b[i] / x[i];
                let mut status = Available;
                for (&v, q) in b.iter().zip(&m.jacobian[i]).filter(|(v, _)| **v != 0.) {
                    let Some(action) = q.action else {
                        status = q.status;
                        break;
                    };
                    d[i] += amount * action * v;
                }
                if !d[i].is_finite() {
                    status = Nonfinite
                }
                out.row_status[i].push(status);
                out.eos_gauge_rows[i].push((status == Available).then_some(x[i] * d[i]));
            }
            for (r, v) in combinations.iter().enumerate() {
                let mut status = Available;
                let mut value = 0.;
                for (i, &c) in v.iter().enumerate().filter(|(_, c)| **c != 0.) {
                    status = *out.row_status[i].last().unwrap();
                    if status != Available {
                        break;
                    }
                    value += c * d[i]
                }
                if !value.is_finite() {
                    status = Nonfinite
                }
                out.neutral_status[r].push(status);
                out.neutral_actions[r].push((status == Available).then_some(value));
            }
        }
        if formal {
            out.gamma = out
                .axes
                .iter()
                .map(|&i| out.eos_gauge_rows[i].clone())
                .collect()
        }
        Ok(out)
    }
}
