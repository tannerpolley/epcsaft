use super::Point;
use crate::compare::{Expected, Key, Mode, Row};
use epcsaft_props::{
    DerivativeOrder::{Hessian, IsothermalPhaseHessian, PhaseHessian},
    HelmholtzModel, NeutralProperty,
    PartialHeatCapacities::*,
    ReactionLogPolynomial,
    actions::{PropertyObservable::*, *},
    density::{
        DensityBranch::{self, *},
        DensityRequest,
    },
    evaluate_ideal_properties, evaluate_reaction_properties, reaction_thermochemistry_density,
    reference::*,
    surface::asl_record::{
        IonicReferenceAslRecord, ionic_reference_asl_record, property_asl_record,
    },
};

pub(crate) struct Rows<'a>(pub(crate) &'a str, pub(crate) Vec<Expected>);
impl Rows<'_> {
    pub(crate) fn add(
        &mut self,
        name: &str,
        order: u8,
        unit: &str,
        value: Option<f64>,
        cause: &str,
    ) {
        let key = Key {
            case: self.0.into(),
            observable: name.into(),
            order,
            indices: if order == 0 {
                "-".into()
            } else {
                (0..order)
                    .map(|k| k.to_string())
                    .collect::<Vec<_>>()
                    .join(".")
            },
            unit: unit.into(),
        };
        self.1.push(Expected::new(
            Row {
                key,
                value,
                cause: if value.is_some() { "-" } else { cause }.into(),
            },
            Mode::Relative1e12,
        ));
    }
    pub(crate) fn val(&mut self, name: &str, x: f64, u: &str) {
        self.add(name, 0, u, Some(x), "-");
    }
    pub(crate) fn exact(&mut self, name: &str, x: f64, u: &str) {
        self.val(name, x, u);
        self.1.last_mut().unwrap().mode = Mode::ExactBits;
    }
    pub(crate) fn tag(&mut self, name: &str, x: usize) {
        self.exact(name, x as f64, "1");
    }
    pub(crate) fn vector(&mut self, name: &str, x: &[f64], u: &str) {
        self.tag(&format!("{name}.size"), x.len());
        for (i, &v) in x.iter().enumerate() {
            self.val(&format!("{name}.{i}"), v, u);
        }
    }
    // Coordinates are T, V, two amounts, then m, sigma, epsilon/k and kij.
    fn energy_columns(&mut self, g: &[f64], h: &[f64]) {
        let axes = ["K", "m3", "mol", "mol", "1", "A", "K", "1"];
        let unit = |i: usize, j: Option<usize>| {
            let mut u = String::from("mol");
            for k in [Some(i), j].into_iter().flatten() {
                if axes[k] != "1" {
                    u.push_str("_per_");
                    u.push_str(axes[k]);
                }
            }
            u
        };
        self.tag("gradient.size", g.len());
        for (i, &v) in g.iter().enumerate() {
            self.val(&format!("gradient.{i}"), v, &unit(i, None));
        }
        self.tag("hessian.size", h.len());
        for (i, &v) in h.iter().enumerate() {
            self.val(
                &format!("hessian.{i}"),
                v,
                &unit(i / g.len(), Some(i % g.len())),
            );
        }
    }
    pub(crate) fn chunks(&mut self, key: &str, s: &str) {
        self.tag(&format!("{key}_len"), s.len());
        for (i, chunk) in s.as_bytes().chunks(6).enumerate() {
            let mut bytes = [0; 8];
            bytes[2..2 + chunk.len()].copy_from_slice(chunk);
            self.exact(&format!("{key}.{i}"), u64::from_be_bytes(bytes) as f64, "1")
        }
    }
    fn action(&mut self, k: &str, r: &PropertyActionResult) {
        let u = match r.observable {
            Pressure => "Pa",
            ResidualEnthalpy | TotalEnthalpy => "J_per_mol",
            ResidualIsochoricHeatCapacity
            | ResidualIsobaricHeatCapacity
            | TotalIsobaricHeatCapacity => "J_per_mol_K",
            LogFugacityCoefficient => "1",
            _ => unreachable!(),
        };
        self.tag(&format!("{k}.observable"), r.observable as usize);
        self.tag(&format!("{k}.component"), r.component.map_or(0, |v| v + 1));
        self.tag(&format!("{k}.status"), r.status as usize);
        self.tag(&format!("{k}.energy_order"), r.energy_order);
        let status = format!("{:?}", r.status);
        self.add(&format!("{k}.value"), 0, u, r.value, &status);
        self.add(
            &format!("{k}.action"),
            r.energy_order as u8,
            u,
            r.action,
            &status,
        );
    }
    fn dense<D>(&mut self, a: DensePropertyActions<D>) {
        self.tag("axes", a.axes.len());
        self.tag("formal_ionic", a.formal_ionic as usize);
        for (i, row) in a.jacobian.iter().enumerate() {
            for (j, r) in row.iter().enumerate() {
                self.action(&format!("J.{i}.{j}"), r);
            }
        }
        for (i, row) in a.hessian.iter().enumerate() {
            for (j, col) in row.iter().enumerate() {
                for (k, r) in col.iter().enumerate() {
                    self.action(&format!("H.{i}.{j}.{k}"), r);
                }
            }
        }
    }
}
fn branch(b: DensityBranch) -> usize {
    match b {
        Unspecified => 0,
        Vapor => 1,
        Liquid => 2,
    }
}
const HEAT: [&str; 5] = [
    "J_per_mol",
    "J_per_mol",
    "J_per_mol_K",
    "J_per_mol_K",
    "J_per_mol_K",
];

pub(super) fn evaluate(id: &str, q: &Point, op: &str, order: u8) -> Vec<Expected> {
    if q.name == "bad_unit" {
        let mut a = Rows(id, vec![]);
        match q.record.model.build_model() {
            Err(epcsaft_core::Failure::Declaration(msg, _))
                if msg.contains("unit nm") && msg.contains("expected angstrom") =>
            {
                a.add("admission", 0, "1", None, "InvalidUnit")
            }
            Ok(_) => a.tag("admission", 1),
            Err(e) => panic!("{id}: {e}"),
        }
        return a.1;
    }
    let m = q.model();
    let (t, r, p, x, b) = (q.t, q.rho, q.p, q.x.as_slice(), q.branch);
    let mut a = Rows(id, vec![]);
    let v = 1. / r;
    let dim = x.len() + 2;
    let mut d = vec![0.; dim];
    d[0] = 1.;
    let n = usize::from(order);
    let dt = DensityActionDirection {
        temperature: 1.,
        composition: vec![0.; x.len()],
        ..Default::default()
    };
    let pt = PressureActionDirection {
        temperature: 1.,
        composition: vec![0.; x.len()],
        ..Default::default()
    };
    let pp = PressureActionDirection {
        temperature: 0.,
        pressure: 1e5,
        ..pt.clone()
    };
    let obs = [
        ResidualEnthalpy,
        ResidualIsobaricHeatCapacity,
        ResidualIsochoricHeatCapacity,
    ];
    let f = &m.parameters().fixed;
    match op {
        "admit_document" => {
            a.tag("components", m.parameters().component_count());
            a.vector("segment_count", &m.parameters().segment_count, "1");
            a.vector("sigma", &m.parameters().sigma_constant, "A");
            a.vector("epsilon", &m.parameters().dispersion_energy_over_k, "K");
            a.vector("mass", &f.molar_mass_kg_per_mol, "kg_per_mol");
        }
        "model_parameters" => {
            for (i, (param, value)) in m
                .active_parameters()
                .iter()
                .zip(m.active_parameter_values())
                .enumerate()
            {
                a.tag(
                    &format!("family.{i}"),
                    epcsaft_props::ParameterFamily::ALL
                        .iter()
                        .position(|k| *k == param.family)
                        .unwrap(),
                );
                for (j, &k) in param.indices.iter().enumerate() {
                    a.tag(&format!("index.{i}.{j}"), k);
                }
                a.exact(&format!("value.{i}"), value, ["1", "A", "K", "1"][i]);
            }
        }
        "density_bounds" => {
            a.val(
                "packing",
                m.packing_fraction_coefficient(t, x).unwrap(),
                "m3_per_mol",
            );
            a.val(
                "upper",
                m.molar_density_upper_bound(t, x).unwrap(),
                "mol_per_m3",
            );
        }
        "density_diagnostics" => {
            let z = m.density_diagnostics(t, p, x, &Default::default()).unwrap();
            a.tag("coverage", z.coverage as usize);
            a.tag("crossings", z.declared_crossings);
            a.tag("spinodals", z.spinodals.len());
            a.tag("roots", z.pressure_roots.len());
            for (i, u) in z.pressure_roots.iter().enumerate() {
                a.val(&format!("rho.{i}"), u.molar_density, "mol_per_m3");
                a.exact(&format!("sign.{i}"), u.mechanical_sign as f64, "1");
            }
        }
        "density_root" | "density_refine" => {
            let z = m
                .density_root(
                    t,
                    p,
                    x,
                    DensityRequest {
                        branch: b,
                        ..Default::default()
                    },
                )
                .unwrap();
            a.tag("branch", branch(z.branch));
            a.tag("stop", z.convergence.stop as usize);
            a.tag("roots", z.stable_root_count.unwrap_or(0));
            a.val("rho", z.molar_density, "mol_per_m3");
            a.val("slope", z.pressure_density_derivative, "Pa_m3_per_mol");
            let c = z.pressure_closure;
            a.exact("target", c.target_pressure_pa, "Pa");
            a.tag("met", c.requested_tolerance_met as usize);
            a.tag("floor", c.witness.is_some() as usize);
            if op == "density_root" {
                // Closure is an expected-zero identity in Pa, scaled by target pressure.
                a.val("closure", c.signed_residual_pa, "Pa");
                a.1.last_mut().unwrap().natural_scale = Some(p);
            }
            if let Some(w) = c.witness {
                a.exact("lower", w.lower_density, "mol_per_m3");
                a.exact("upper", w.upper_density, "mol_per_m3");
            }
        }
        "evaluate" | "phase_hessian" | "isothermal_phase_hessian" => {
            let kind = match op {
                "phase_hessian" => PhaseHessian,
                "isothermal_phase_hessian" => IsothermalPhaseHessian,
                _ => Hessian,
            };
            let z = m.evaluate(t, v, x, kind).unwrap();
            a.val("energy", z.value, "mol");
            a.energy_columns(&z.gradient, &z.hessian);
            a.vector("sites", &z.site_fractions, "1");
        }
        "state_pressure" => a.val("pressure", m.state_pressure(t, r, x).unwrap(), "Pa"),
        "state" | "state_at_pressure" | "singular" | "response" | "calorics" | "unavailable" => {
            let s = if op == "state_at_pressure" {
                m.state_at_pressure(t, p, x, b, None, true, false, Omit)
                    .unwrap()
            } else {
                m.state(t, r, x, true, if op == "calorics" { Include } else { Omit })
                    .unwrap()
            };
            match op {
                "response" => {
                    for (k, y, u) in [
                        ("kT", s.isothermal_compressibility, "per_Pa"),
                        ("alpha", s.isobaric_expansivity, "per_K"),
                        ("sound", s.speed_of_sound, "m_per_s"),
                        ("JT", s.joule_thomson_coefficient, "K_per_Pa"),
                    ] {
                        a.add(k, 0, u, y, "unavailable");
                    }
                }
                "calorics" | "unavailable" => {
                    a.tag("thermal", s.thermochemistry_status as usize);
                    for (i, &y) in s.calorics.iter().enumerate() {
                        a.add(
                            &format!("caloric.{i}"),
                            0,
                            HEAT[i % 5],
                            y,
                            "OutsideInterval",
                        );
                    }
                    if op == "calorics" {
                        for (i, &y) in s
                            .partial_molar_isobaric_heat_capacity
                            .as_ref()
                            .unwrap()
                            .iter()
                            .enumerate()
                        {
                            a.add(
                                &format!("partial_cp.{i}"),
                                0,
                                "J_per_mol_K",
                                y,
                                "unavailable",
                            );
                        }
                    }
                }
                _ => {
                    a.exact("temperature", s.temperature, "K");
                    a.tag("branch", branch(s.returned_density_branch()));
                    a.tag("mismatch", s.density_branch_mismatch() as usize);
                    if op == "state_at_pressure" {
                        a.val("rho", s.molar_density, "mol_per_m3");
                    } else {
                        a.exact("rho", s.molar_density, "mol_per_m3");
                    }
                    a.val("pressure", s.pressure, "Pa");
                    a.val("slope", s.pressure_density_derivative, "Pa_m3_per_mol");
                    for (k, y) in [
                        ("Z", s.compressibility_factor),
                        ("ar", s.residual_helmholtz),
                        ("hc", s.hard_chain),
                        ("disp", s.dispersion),
                        ("assoc", s.association),
                        ("dh", s.debye_huckel),
                        ("msa", s.msa),
                        ("born", s.born),
                        ("polar", s.dipolar),
                        ("epsilon", s.bulk_relative_permittivity),
                    ] {
                        a.val(k, y, "1");
                    }
                    for (i, &xi) in s.composition.iter().enumerate() {
                        a.exact(&format!("x.{i}"), xi, "1");
                        a.add(
                            &format!("phi.{i}"),
                            0,
                            "1",
                            s.log_fugacity_coefficient.as_ref().and_then(|y| y[i]),
                            "nonpositive_Z_ref",
                        );
                    }
                    if op == "singular" {
                        a.add(
                            "kT",
                            0,
                            "per_Pa",
                            s.isothermal_compressibility,
                            "nonpositive_P_rho",
                        );
                    }
                }
            }
        }
        "states" => {
            let run = |workers| {
                m.states(
                    &[t, 320., -1., t],
                    &[r],
                    &[x.to_vec()],
                    false,
                    b,
                    true,
                    workers,
                    Omit,
                )
                .unwrap()
            };
            let z = run(1);
            let other = run(3);
            assert_eq!(z.status, other.status);
            for (i, s) in z.rows.iter().enumerate() {
                a.tag(&format!("status.{i}"), z.status[i] as usize);
                let y = s.as_ref().map(|s| s.pressure);
                assert_eq!(
                    y.map(f64::to_bits),
                    other.rows[i].as_ref().map(|s| s.pressure.to_bits())
                );
                a.add(&format!("P.{i}"), 0, "Pa", y, "ParameterError");
            }
        }
        "log_fugacity_terms" => {
            let z = m.log_fugacity_terms(t, r, x).unwrap();
            a.val("lnZ", z.log_compressibility_factor, "1");
            for (i, (&h, &d)) in z.hard_chain.iter().zip(&z.dispersion).enumerate() {
                a.val(&format!("hc.{i}"), h.unwrap(), "1");
                a.val(&format!("disp.{i}"), d.unwrap(), "1");
            }
        }
        "permittivity_series" => a.vector(
            "epsilon",
            &m.bulk_relative_permittivity_series(
                &[t, 1.],
                &[r, 2.],
                &x.iter().map(|&v| vec![v, 0.]).collect::<Vec<_>>(),
                &[],
            )
            .unwrap(),
            "1",
        ),
        "ideal_coverage" | "ideal_properties" => {
            let z = evaluate_ideal_properties(m.thermochemistry().unwrap(), t, r, x).unwrap();
            a.tag("coverage", z.status as usize);
            if op == "ideal_properties" {
                for (i, y) in z.value.unwrap().into_iter().enumerate() {
                    a.val(&format!("ideal.{i}"), y, HEAT[i]);
                }
            }
        }
        "reaction_log" => {
            let z = evaluate_reaction_properties(
                &ReactionLogPolynomial {
                    a: 1.,
                    b: 2.,
                    c: 3.,
                    d: 4.,
                    e: 5.,
                    f: 6.,
                    reference_temperature: 2.,
                    temperature_min: 1.,
                    temperature_max: 2.,
                    standard_state_id: "density".into(),
                },
                2.,
            )
            .unwrap();
            for (i, y) in [
                z.ln_k,
                z.derivative,
                z.second_derivative,
                z.third_derivative,
            ]
            .into_iter()
            .enumerate()
            {
                a.val(
                    &format!("logK.{i}"),
                    y,
                    ["1", "per_K", "per_K2", "per_K3"][i],
                );
            }
        }
        "reaction_thermochemistry_density" => {
            let z = reaction_thermochemistry_density(m.thermochemistry().unwrap(), &[-1., 2.], t)
                .unwrap();
            a.tag("status", z.status as usize);
            a.val("G", z.gibbs, "J_per_mol");
            a.val("H", z.enthalpy, "J_per_mol");
            a.val("Cp", z.heat_capacity, "J_per_mol_K");
            a.val("lnK", z.ln_k_density, "1");
        }
        "residual_energy_action" | "join" => {
            let z = m.residual_energy_action(t, v, x, &vec![d; n]).unwrap();
            a.tag("status", z.status as usize);
            a.add(
                "energy.action",
                order,
                "mol",
                z.action,
                &format!("{:?}", z.status),
            );
        }
        "contracted_energy_hessian" => {
            let mut dv = vec![0.; dim];
            dv[1] = v;
            let (status, h) = m
                .contracted_energy_hessian(t, v, x, std::slice::from_ref(&d), &[d.clone(), dv])
                .unwrap();
            a.tag("status", status as usize);
            for (i, y) in h.into_iter().enumerate() {
                a.add(&format!("triangle.{i}"), 3, "mol", Some(y), "-");
            }
        }
        "repeated_direction_energy_gradient" => {
            let z = m
                .repeated_direction_energy_gradient(t, v, x, &d, &[0, 1, 2, 3])
                .unwrap();
            a.tag("status", z.status as usize);
            a.energy_columns(&z.gradient, &[]);
        }
        "density_actions" | "pressure_actions" | "pressure_first_actions" => {
            let batches = match op {
                "density_actions" => vec![m.density_actions(t, r, x, &obs, &vec![dt; n]).unwrap()],
                "pressure_actions" => {
                    vec![m.pressure_actions(t, p, x, b, &obs, &vec![pt; n]).unwrap()]
                }
                _ => m
                    .pressure_first_actions(t, p, x, b, &obs, &[pt, pp])
                    .unwrap(),
            };
            for (i, z) in batches.iter().enumerate() {
                for (j, y) in z.results.iter().enumerate() {
                    a.action(&format!("row.{i}.{j}"), y);
                }
            }
        }
        "density_derivatives" => {
            let dr = DensityActionDirection {
                temperature: 0.,
                molar_density: r,
                ..dt.clone()
            };
            a.dense(
                m.density_derivatives(t, r, x, &obs, &[dt, dr], true)
                    .unwrap(),
            );
        }
        "pressure_cv_wide" => a.add(
            "H.2.1.1.action",
            4,
            "J_per_mol_K",
            Some(super::replay::wide_cv_pp(&m, q, pp.pressure)),
            "-",
        ),
        "pressure_derivatives" => a.dense(
            m.pressure_derivatives(t, p, x, b, &obs, &[pt, pp], true)
                .unwrap(),
        ),
        "log_fugacity_amount_jacobian" => {
            a.dense(m.log_fugacity_amount_jacobian(t, p, x, b, 2.).unwrap())
        }
        "thermodynamic_factor" => {
            let z = m.thermodynamic_factor(t, p, x, b, 2., &[1], &[]).unwrap();
            a.tag("axis", z.axes[0]);
            a.tag("dependent", z.dependent[0]);
            a.val("gamma", z.gamma[0][0].unwrap(), "1");
        }
        "virial_coefficients" => {
            let z = m.virial_coefficients(t, x, true, false).unwrap();
            a.val("B", z.second, "m3_per_mol");
            a.val("C", z.third, "m6_per_mol2");
            a.val("D", z.fourth.unwrap(), "m9_per_mol3");
        }
        "virial_coefficient_actions" => {
            let z = m
                .virial_coefficient_actions(t, x, 1., &[0.1, -0.1])
                .unwrap();
            a.val("dB", z.second_action, "m3_per_mol");
            a.val("dC", z.third_action, "m6_per_mol2");
        }
        "neutral_property" => {
            let z = m
                .neutral_property(t, r, NeutralProperty::Pressure, Hessian)
                .unwrap();
            a.val("P", z.value, "Pa");
            a.val("dT", z.gradient[0], "Pa_per_K");
            a.val("drho", z.gradient[1], "Pa_m3_per_mol");
            for (i, y) in z.hessian.into_iter().enumerate() {
                a.val(
                    &format!("H.{i}"),
                    y,
                    [
                        "Pa_per_K2",
                        "Pa_m3_per_mol_K",
                        "Pa_m3_per_mol_K",
                        "Pa_m6_per_mol2",
                    ][i],
                );
            }
        }
        "charge_form_factor" => {
            let z = m.charge_form_factor(0.3, r, x, 3).unwrap();
            a.val("Q", z.q, "per_A3");
            a.vector("omega", &z.omega, "1");
            for (i, y) in z.q_derivatives.into_iter().enumerate() {
                a.val(&format!("Q.{i}"), y, ["per_A2", "per_A", "1"][i]);
            }
        }
        "refusal" if q.name == "bond" => {
            let dx = DensityActionDirection {
                composition: vec![-2., 1., 1.],
                ..Default::default()
            };
            let z = m.density_actions(t, r, x, &[Pressure], &[dx]).unwrap();
            a.action("insertion", &z.results[0]);
        }
        "property_asl_record" => a.chunks(
            "wire",
            &property_asl_record(q.record.clone(), &f.charge_number).unwrap(),
        ),
        "asl_pressure_chart" => {
            let s = m
                .state_at_pressure(t, p, x, b, None, true, false, Omit)
                .unwrap();
            a.val("rho", s.molar_density, "mol_per_m3");
            a.val("Cp", s.calorics[13].unwrap(), "J_per_mol_K");
            let first = m
                .pressure_actions(t, p, x, b, &[TotalIsobaricHeatCapacity], &[pt])
                .unwrap();
            a.val("rho_T", first.density_action[0], "mol_per_m3_K");
            a.val("Cp_T", first.results[0].action.unwrap(), "J_per_mol_K2");
        }
        _ => references(&mut a, q, &m, op),
    }
    a.1
}
fn references(a: &mut Rows<'_>, q: &Point, m: &HelmholtzModel, op: &str) {
    let (t, p) = (q.t, q.p);
    let pure = [1., 0., 0., 0.];
    let salt = Formula {
        ions: [1, 2],
        stoichiometry: [1, 1],
    };
    let x = [0.99, 0., 0., 0.01];
    let weight = [0., 1., 1., -1.];
    let reference = || m.infinite_dilution_reference(t, p, &pure, salt).unwrap();
    match op {
        "ionic_reference_asl_record" => {
            let f = &m.parameters().fixed;
            let w = ionic_reference_asl_record(
                IonicReferenceAslRecord {
                    model: q.record.model.clone(),
                    solvent_fractions: pure.to_vec(),
                    ions: salt.ions,
                    stoichiometry: [1, 1],
                },
                &f.charge_number,
                &f.molar_mass_kg_per_mol,
            )
            .unwrap();
            a.chunks("wire", &w);
            a.vector("ionic", &reference().log_fugacity.unwrap(), "1");
        }
        "refusal" => {
            let e = m.infinite_dilution_reference(t, p, &q.x, salt).unwrap_err();
            assert!(e.to_string().contains("IonicReferenceBackground"));
            a.add("reference", 0, "1", None, "IonicReferenceBackground");
        }
        "formula_composition" => {
            a.vector("x", &m.formula_composition(&pure, salt, 0.2).unwrap(), "1")
        }
        "solvent_reference" => {
            let z = m.solvent_reference(t, p, &pure).unwrap();
            a.val("rho", z.solvent_state.density(), "mol_per_m3");
            a.val("lnphi", z.solvent_state.log_phi[0].unwrap(), "1");
        }
        "solvent_activity" => {
            let z = m
                .solvent_activity(t, p, &x, &m.solvent_reference(t, p, &pure).unwrap())
                .unwrap();
            a.val("activity", z.solvent_activity, "1");
        }
        "infinite_dilution_reference" => a.vector("lnphi", &reference().log_fugacity.unwrap(), "1"),
        "electrolyte_activity" => {
            let z = m
                .electrolyte_activity(t, p, &pure, 0.2, &reference())
                .unwrap();
            a.vector("ion", &z.single_ion, "1");
            a.val("gamma_m", z.mean_ionic_molality_scale, "1");
            a.val("gamma_x", z.mean_ionic_mole_fraction_scale, "1");
            a.val("gamma_c", z.mean_ionic_molarity_scale, "1");
            a.val("strength", z.ionic_strength_mol_per_kg, "mol_per_kg");
        }
        "aqueous_ph" => {
            let y = m.formula_composition(&pure, salt, 0.2).unwrap();
            let z = m
                .aqueous_ph(t, p, &y, &reference(), 1, 0, 1., "eos")
                .unwrap();
            a.val("pH", z.ph.unwrap(), "1");
            a.val("aH", z.hydrogen_activity, "1");
        }
        "apparent_properties" => {
            let z = m
                .apparent_formula_properties(t, p, &pure, salt, 0.001, Some(0.0005))
                .unwrap();
            a.val("V", z.volume.value.unwrap(), "m3_per_mol");
            a.val(
                "relative_H",
                z.relative_enthalpy.value.unwrap(),
                "J_per_mol",
            );
            a.tag("status", z.enthalpy.status as usize);
            a.add(
                "H",
                0,
                "J_per_mol",
                z.enthalpy.value,
                "MissingThermochemistry",
            );
        }
        "henry_constants" => {
            let z = &m.henry_constants(t, p, &pure, &[3]).unwrap()[0];
            a.tag("probe", z.component_index);
            a.val("H", z.henry_constant_px.unwrap(), "Pa");
            a.val("raw", z.raw_log_reference.unwrap(), "1");
        }
        "sechenov" => {
            let z = &m.sechenov(t, p, &pure, &[3], salt, 0.2).unwrap()[0];
            a.tag(
                "status",
                match z.status {
                    SechenovStatus::Available => 3,
                    SechenovStatus::Unresolved => 2,
                    SechenovStatus::Nonfinite => 1,
                    SechenovStatus::EndpointUnavailable => 0,
                },
            );
            a.val("k", z.candidate.unwrap(), "kg_per_mol_salt");
        }
        "osmotic_pressure" | "osmotic_actions" => {
            let z = m
                .osmotic_pressure(t, p, &x, 0, OsmoticRequest::Exact)
                .unwrap();
            if op == "osmotic_pressure" {
                a.tag("status", z.status as usize);
                a.val("Pi", z.value().unwrap(), "Pa");
                a.val("Pi_cv", z.osmotic_pressure_constant_volume.unwrap(), "Pa");
                a.val("ln_a", z.ln_solvent_activity.unwrap(), "1");
            } else {
                let axis = PressureActionDirection {
                    temperature: 1.,
                    composition: vec![0.; 4],
                    ..Default::default()
                };
                let y = m.osmotic_derivatives(&z, &[axis], true).unwrap();
                a.val("Pi_T", y.first[0][0].unwrap(), "Pa_per_K");
                a.val("Pi_TT", y.second[0][0][0].unwrap(), "Pa_per_K2");
            }
        }
        "reference_taylor" => {
            let y = m
                .reference_taylor(
                    &reference().solvent_state,
                    &weight,
                    &PressureActionDirection {
                        temperature: 1.,
                        ..Default::default()
                    },
                    3,
                )
                .unwrap();
            for (i, v) in y.contraction.into_iter().enumerate() {
                a.val(
                    &format!("C.{i}"),
                    v.unwrap(),
                    ["1", "per_K", "per_K2", "per_K3"][i],
                );
            }
        }
        "reaction_references" => {
            let decl = NeutralReferenceDeclaration {
                solvent_index: 0,
                solute_molality_ratios: vec![0., 1., 1., 1.],
                standard_molality_mol_per_kg: 1.,
                species_reference: vec![],
            };
            let reaction = ReactionReference {
                stoichiometry: weight.to_vec(),
                reference_pressure_pa: None,
                source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
            };
            let z = m.reaction_references(t, p, &decl, &[reaction], 2).unwrap();
            for (i, j, u) in [
                (0, 0, "1"),
                (1, 0, "per_K"),
                (2, 0, "per_K2"),
                (0, 1, "per_Pa"),
            ] {
                let d = z[0]
                    .derivatives
                    .iter()
                    .find(|d| d.temperature_order == i && d.pressure_order == j)
                    .unwrap();
                a.val(&format!("C.{i}.{j}"), d.value.unwrap(), u);
            }
        }
        "pure_reference" => {
            let z = m.pure_reference(t, p, 0, Liquid).unwrap();
            a.tag("available", (z.status == MixingStatus::Available) as usize);
            a.val("rho", z.state.unwrap().density(), "mol_per_m3");
        }
        "mixing_properties" => {
            let z = m
                .mixing_properties(t, p, &[0.8, 0., 0., 0.2], Liquid, &[Liquid; 4])
                .unwrap();
            a.val("mix_G", z.mixing_gibbs.unwrap(), "J_per_mol");
            a.val("mix_H", z.mixing_enthalpy.unwrap(), "J_per_mol");
            a.val("excess_G", z.excess_gibbs.unwrap(), "J_per_mol");
        }
        _ => unreachable!("{op}"),
    }
}
