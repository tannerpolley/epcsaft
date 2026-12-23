//! Neutral virials on the zero-density chart, in powers of m³/mol.
use crate::{
    HelmholtzModel, ParameterFamily, VirialParameterStatus as Status,
    parameters::{lift, positive, require},
};
use epcsaft_core::{Failure, Jet, Scalar, Taylor, implicit::Lanes};
use epcsaft_eos::{association, dispersion, geometry, hard_chain, multipole};

#[derive(Debug, Clone)]
pub struct VirialParameterColumn {
    pub status: Status,
    pub second: Option<f64>,
    pub third: Option<f64>,
}
#[derive(Debug, Clone, Default)]
pub struct VirialCoefficients {
    pub second: f64,
    pub third: f64,
    pub fourth: Option<f64>,
    pub parameter_columns: Vec<VirialParameterColumn>,
}
#[derive(Debug, Clone, Default)]
pub struct VirialCoefficientActions {
    pub second: f64,
    pub third: f64,
    pub second_action: f64,
    pub third_action: f64,
}
impl HelmholtzModel {
    fn vacuum<S: Lanes<Real = f64>>(
        &self,
        t: S,
        rho: S,
        x: &[S],
        theta: &[S],
    ) -> Result<S, Failure> {
        if self.parameters().fixed.ideal_gas {
            return Ok(S::ZERO);
        }
        let p = lift(self.parameters(), self.active_parameters(), theta);
        let mut g = geometry::Geometry::default();
        geometry::prepare(t, rho, x, &p, geometry::Mode::Vacuum, &mut g)?;
        let chain = hard_chain::evaluate(x, &p, &g)?.chain;
        let dispersion = dispersion::evaluate(t, x, &p, &g)?.energy;
        let association = if p.site_count() == 0 {
            S::ZERO
        } else {
            association::evaluate(
                &g,
                &p,
                &self.association_plan(),
                |_, _| Err(Failure::Shape("ionic edge on neutral chart")),
                &mut Default::default(),
            )?
            .energy
        };
        let polar = multipole::evaluate(t, x, &p, &g, &mut Default::default())?.total();
        Ok(chain + dispersion + association + polar)
    }

    // Two density labels and one independent action give B', C' directly.
    fn virial_action(
        &self,
        t: f64,
        x: &[f64],
        dt: f64,
        dx: &[f64],
        parameter: Option<usize>,
    ) -> Result<(f64, f64), Failure> {
        let seed = |v, d| Jet::<f64, 8>::seed(v, &[0., 0., d]);
        let amounts = x
            .iter()
            .enumerate()
            .map(|(i, &v)| seed(v, dx.get(i).copied().unwrap_or_default()))
            .collect::<Vec<_>>();
        let theta = self
            .active_parameter_values()
            .iter()
            .enumerate()
            .map(|(i, &v)| seed(v, f64::from(Some(i) == parameter)))
            .collect::<Vec<_>>();
        let f = self.vacuum(seed(t, dt), Jet::seed(0., &[1., 1., 0.]), &amounts, &theta)?;
        Ok((f.lanes()[5], f.mixed()))
    }

    /// T² d²B/dT² for the thermal characteristic gradient at zero density.
    pub fn second_virial_thermal_curvature(&self, t: f64, x: &[f64]) -> Result<f64, Failure> {
        require(positive(t), "temperature")?;
        self.validate_composition(x)?;
        self.require_neutral_virial()?;
        let constants = |v: &[f64]| {
            v.iter()
                .copied()
                .map(Jet::<f64, 8>::from_f64)
                .collect::<Vec<_>>()
        };
        let f = self.vacuum(
            Jet::seed(t, &[0., t, t]),
            Jet::seed(0., &[1., 0., 0.]),
            &constants(x),
            &constants(&self.active_parameter_values()),
        )?;
        Ok(f.mixed())
    }

    pub fn virial_coefficient_actions(
        &self,
        t: f64,
        x: &[f64],
        dt: f64,
        dx: &[f64],
    ) -> Result<VirialCoefficientActions, Failure> {
        let v = self.virial_coefficients(t, x, false, false)?;
        require(
            dt.is_finite()
                && (dx.is_empty() || dx.len() == x.len())
                && dx.iter().all(|v| v.is_finite())
                && dx.iter().sum::<f64>().abs() <= f64::EPSILON * x.len() as f64,
            "invalid virial direction",
        )?;
        let (second_action, third_action) = if dt == 0. && dx.is_empty() {
            (0., 0.)
        } else {
            self.virial_action(t, x, dt, dx, None)?
        };
        if !second_action.is_finite() || !third_action.is_finite() {
            return Err(Failure::Arithmetic("nonfinite virial coefficient action"));
        }
        Ok(VirialCoefficientActions {
            second: v.second,
            third: v.third,
            second_action,
            third_action,
        })
    }

    pub fn require_neutral_virial(&self) -> Result<(), Failure> {
        require(
            self.parameters()
                .fixed
                .charge_number
                .iter()
                .all(|&z| z == 0),
            "virial coefficients: charged declaration is nonanalytic at zero density",
        )
    }

    pub fn virial_coefficients(
        &self,
        t: f64,
        x: &[f64],
        fourth: bool,
        parameter_columns: bool,
    ) -> Result<VirialCoefficients, Failure> {
        require(positive(t), "temperature")?;
        self.validate_composition(x)?;
        self.require_neutral_virial()?;
        let mut result = if fourth {
            self.virial_series::<4>(t, x)?
        } else {
            self.virial_series::<3>(t, x)?
        };
        if parameter_columns {
            for (a, active) in self.active_parameters().iter().enumerate() {
                let mut column = VirialParameterColumn {
                    status: Status::Available,
                    second: None,
                    third: None,
                };
                if active.family == ParameterFamily::DispersionEnergyOverK
                    && x[active.indices[0]] == 0.
                {
                    // An absent species weights every affected pair by zero,
                    // even where the unlike geometric mean alone is singular.
                    column.second = Some(0.);
                    column.third = Some(0.);
                } else if active.family == ParameterFamily::PathwayWeight
                    && active.indices[0] == 1
                    && x.get(self.parameters().fixed.pathway_loading[1] as usize) == Some(&0.)
                {
                    column.status = Status::UndefinedLoading;
                } else {
                    match self.virial_action(t, x, 0., &[], Some(a)) {
                        Ok((b, c)) if b.is_finite() && c.is_finite() => {
                            column.second = Some(b);
                            column.third = Some(c)
                        }
                        Ok(_) | Err(Failure::Arithmetic(_)) => column.status = Status::Nonfinite,
                        Err(Failure::Unavailable { cause, .. }) if cause.contains("chain cap") => {
                            column.status = Status::DipolarChainCap
                        }
                        Err(Failure::Unavailable { cause, .. })
                            if cause == "singular unlike geometric energy" =>
                        {
                            column.status = Status::UnlikeEnergyRoot
                        }
                        Err(e) => return Err(e),
                    }
                }
                result.parameter_columns.push(column);
            }
        }
        Ok(result)
    }
    fn virial_series<const N: usize>(
        &self,
        t: f64,
        x: &[f64],
    ) -> Result<VirialCoefficients, Failure> {
        let constants = |a: &[f64]| {
            a.iter()
                .copied()
                .map(Taylor::<f64, N>::from_f64)
                .collect::<Vec<_>>()
        };
        let f = self.vacuum(
            Taylor::from_f64(t),
            Taylor::seed(0., 1.),
            &constants(x),
            &constants(&self.active_parameter_values()),
        )?;
        let c = f.coefficients();
        let result = VirialCoefficients {
            second: c[1],
            third: 2. * c[2],
            fourth: (N == 4).then(|| 3. * c[3]),
            ..Default::default()
        };
        if !result.second.is_finite()
            || !result.third.is_finite()
            || result.fourth.is_some_and(|v| !v.is_finite())
        {
            return Err(Failure::Arithmetic("nonfinite virial coefficient"));
        }
        Ok(result)
    }
}

impl HelmholtzModel {
    /// Coefficient of rho in -s^r/R. Reserve bits 3 and 4 for rho and T.
    pub(crate) fn dilute_entropy(
        &self,
        t: Jet<f64, 16>,
        x: &[Jet<f64, 16>],
        theta: &[Jet<f64, 16>],
    ) -> Result<Jet<f64, 16>, Failure> {
        let expand = |a: &Jet<f64, 16>| {
            let mut y = [0.; 32];
            y[..8].copy_from_slice(&a.lanes()[..8]);
            Jet::from_lanes(y)
        };
        let mut temperature = expand(&t);
        temperature.set(16, 1.);
        let mut density = Jet::ZERO;
        density.set(8, 1.);
        let f = self.vacuum(
            temperature,
            density,
            &x.iter().map(expand).collect::<Vec<_>>(),
            &theta.iter().map(expand).collect::<Vec<_>>(),
        )?;
        let block = |offset: usize| {
            let mut y = [0.; 16];
            y[..8].copy_from_slice(&f.lanes()[offset..offset + 8]);
            Jet::from_lanes(y)
        };
        let coefficient = block(8) + t * block(24);
        require(
            positive(coefficient.center()),
            "nonpositive dilute entropy coefficient",
        )?;
        Ok(coefficient)
    }
}
