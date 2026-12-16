//! Reclose the aqueous liquid witnesses in wider arithmetic at the requested T,P.
//! Jet bits 0 and 1 follow the temperature path, bit 2 differentiates V or n_i.
use super::Point;
use epcsaft_core::{
    Jet, Parameters, Scalar, WiderFloat as W, physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_eos::{State, energy};
use epcsaft_props::{density::DensityRequest, reference::Formula};

fn constants<S: Scalar>(p: &Parameters) -> Parameters<S> {
    let lift = |v: &[f64]| v.iter().copied().map(S::from_f64).collect();
    Parameters {
        fixed: p.fixed.clone(),
        ionic_region_relative_permittivity: S::from_f64(p.ionic_region_relative_permittivity),
        charging_c_dielectric: S::from_f64(p.charging_c_dielectric),
        packing_diameter_angstrom: lift(&p.packing_diameter_angstrom),
        screening_diameter_angstrom: lift(&p.screening_diameter_angstrom),
        msa_diameter_angstrom: lift(&p.msa_diameter_angstrom),
        charging_diameter_angstrom: lift(&p.charging_diameter_angstrom),
        ion_suppression_coefficient: lift(&p.ion_suppression_coefficient),
        segment_count: lift(&p.segment_count),
        sigma_constant: lift(&p.sigma_constant),
        sigma_term_amplitude: lift(&p.sigma_term_amplitude),
        permittivity_term_coefficient: lift(&p.permittivity_term_coefficient),
        dipole_moment_dipole_unit: lift(&p.dipole_moment_dipole_unit),
        quadrupole_moment_dipole_unit_angstrom: lift(&p.quadrupole_moment_dipole_unit_angstrom),
        dispersion_energy_over_k: lift(&p.dispersion_energy_over_k),
        k_ij: lift(&p.k_ij),
        k_ij_qq: lift(&p.k_ij_qq),
        k_ij_mu_q: lift(&p.k_ij_mu_q),
        k_ij_reciprocal_temperature_slope: lift(&p.k_ij_reciprocal_temperature_slope),
        l_ij: lift(&p.l_ij),
        association_energy_over_k: lift(&p.association_energy_over_k),
        association_volume: lift(&p.association_volume),
        contact_distance_angstrom: lift(&p.contact_distance_angstrom),
        dielectric_volume_m3_per_mol: lift(&p.dielectric_volume_m3_per_mol),
        dielectric_temperature_k: lift(&p.dielectric_temperature_k),
        temperature_law_coefficient: lift(&p.temperature_law_coefficient),
        cation_pair_mixing: lift(&p.cation_pair_mixing),
        cation_triple_mixing: lift(&p.cation_triple_mixing),
        pathway_weight: lift(&p.pathway_weight),
    }
}
type J = Jet<W, 8>;
const O: W = W::ONE;
const Z: W = W::ZERO;
fn w(z: f64) -> W {
    W::from_f64(z)
}

struct Sample<'a> {
    t: W,
    p: &'a Parameters<J>,
    x: Vec<W>,
    v: W,
}
impl Sample<'_> {
    // Return the value and first two total T derivatives of pressure (axis 1)
    // or the reduced chemical potential (axis 2+i), omitting common ideal terms.
    fn path(&self, axis: usize, vt: W, vtt: W) -> [W; 3] {
        let u = |i| if i == axis { O } else { Z };
        let t = J::seed(self.t, &[O, O, u(0)]);
        let v = J::from_lanes([self.v, vt, vt, vtt, u(1), Z, Z, Z]);
        let mut s = State::new(
            t,
            v,
            self.x
                .iter()
                .enumerate()
                .map(|(i, &a)| J::seed(a, &[Z, Z, u(i + 2)]))
                .collect(),
        );
        // Only the ion-free face needs the regular insertion derivative.
        s.regular = self
            .p
            .fixed
            .charge_number
            .iter()
            .zip(&self.x)
            .all(|(&charge, &amount)| charge == 0 || amount == Z);
        let e = energy(&s, self.p, &mut Default::default())
            .unwrap()
            .residual;
        let [_, _, _, _, a, b, c, d] = *e.lanes();
        let partial = J::from_lanes([a, b, c, d, Z, Z, Z, Z]);
        let res = if axis == 1 {
            J::from_f64(R) * t * (J::ONE / v - partial)
        } else {
            partial - v.log()
        };
        [res.lanes()[0], res.lanes()[1], res.lanes()[3]]
    }
    fn pressure_volume(&self) -> W {
        let t = J::constant(self.t);
        let v = J::seed(self.v, &[O, O, Z]);
        let s = State::new(t, v, self.x.iter().copied().map(J::constant).collect());
        let fvv = energy(&s, self.p, &mut Default::default())
            .unwrap()
            .residual
            .lanes()[3];
        -w(R) * self.t * (O / (self.v * self.v) + fvv)
    }
    fn enthalpy(&self) -> W {
        let t = J::seed(self.t, &[O, Z, Z]);
        let v = J::seed(self.v, &[Z, O, Z]);
        let s = State::new(t, v, self.x.iter().copied().map(J::constant).collect());
        let e = energy(&s, self.p, &mut Default::default())
            .unwrap()
            .residual;
        -w(R) * self.t * (self.t * e.lanes()[1] + self.v * e.lanes()[2])
    }
    fn chemical_potential(&self, i: usize, dp: W) -> [W; 3] {
        let vt = (dp - self.path(1, Z, Z)[1]) / self.pressure_volume();
        let vtt = -self.path(1, vt, Z)[2] / self.pressure_volume();
        self.path(i + 2, vt, vtt)
    }
}

// These are the same solvent, formula amounts and neutral probes as rows::references.
pub(super) fn replay(q: &Point) -> [(&'static str, &'static str, W, W); 6] {
    let m = q.model();
    let p = constants(m.parameters());
    let t = w(q.t);
    let sample = |x: &[f64]| {
        let root = m
            .density_root(
                q.t,
                q.p,
                x,
                DensityRequest {
                    branch: q.branch,
                    ..Default::default()
                },
            )
            .unwrap();
        let mut s = Sample {
            t,
            p: &p,
            x: x.iter().copied().map(w).collect(),
            v: O / w(root.molar_density),
        };
        // Newton corrections lift the converged binary64 root to the wider base.
        for _ in 0..3 {
            s.v += (w(q.p) - s.path(1, Z, Z)[0]) / s.pressure_volume();
        }
        s
    };
    let pure = [1., 0., 0., 0.];
    let a = sample(&pure);
    let b = sample(&[0., 0., 0., 1.]);
    let l = sample(&[0.8, 0., 0., 0.2]);

    let br = sample(
        &m.formula_composition(
            &pure,
            Formula {
                ions: [1, 2],
                stoichiometry: [1, 1],
            },
            0.2,
        )
        .unwrap(),
    );
    let app = sample(&[1. / 1.002, 0.001 / 1.002, 0.001 / 1.002, 0.]);
    let sol = sample(&[0.99, 0., 0., 0.01]);
    let mut osm = sample(&pure);
    let rt = w(R) * t;
    // Sum absolute endpoint contributions in row units before cancellation.
    let (hl, ha, hb) = (l.enthalpy(), a.enthalpy(), b.enthalpy());
    let mix = w(0.8) * (hl - ha) + w(0.2) * (hl - hb);
    let mix_scale = w(0.8) * (hl.abs() + ha.abs()) + w(0.2) * (hl.abs() + hb.abs());
    let (la, lb) = (l.chemical_potential(0, Z)[0], l.chemical_potential(3, Z)[0]);
    let (pa, pb) = (a.chemical_potential(0, Z)[0], b.chemical_potential(3, Z)[0]);
    let g = rt * (w(0.8) * (la - pa) + w(0.2) * (lb - pb));
    let g_scale = rt * (w(0.8) * (la.abs() + pa.abs()) + w(0.2) * (lb.abs() + pb.abs()));
    let salt = br.chemical_potential(3, Z)[0];
    let pure_probe = a.chemical_potential(3, Z)[0];
    let correction = (w(0.018) * w(0.2) * w(2.)).log1p();
    let sec = (salt - pure_probe - correction) / w(10.).log() / w(0.2);
    let sec_scale = (salt.abs() + pure_probe.abs() + correction.abs()) / w(10.).log() / w(0.2);
    let lim = -rt * t * (a.chemical_potential(1, Z)[1] + a.chemical_potential(2, Z)[1] + w(2.) / t);
    let h = app.enthalpy();
    let rel = (h - ha) / w(0.001) + w(2.) * h - lim;
    let rel_scale = (h.abs() + ha.abs()) / w(0.001) + w(2.) * h.abs() + lim.abs();
    let mu = sol.chemical_potential(0, Z);
    // Match solvent chemical potentials before taking pressure actions.
    for _ in 0..3 {
        osm.v += (mu[0] + w(0.99).log() - osm.chemical_potential(0, Z)[0]) * rt
            / (osm.v * osm.pressure_volume());
    }
    let osm_t = osm.chemical_potential(0, Z)[1];
    let pit = rt / osm.v * (osm_t - mu[1]);
    let osm_tt = osm.chemical_potential(0, -pit)[2];
    let pitt = rt / osm.v * (osm_tt - mu[2]);
    [
        ("mixing_properties", "mix_H", mix, mix_scale),
        ("mixing_properties", "excess_G", g, g_scale),
        ("apparent_properties", "relative_H", rel, rel_scale),
        ("sechenov", "k", sec, sec_scale),
        (
            "osmotic_actions",
            "Pi_T",
            pit,
            rt / osm.v * (osm_t.abs() + mu[1].abs()),
        ),
        (
            "osmotic_actions",
            "Pi_TT",
            pitt,
            rt / osm.v * (osm_tt.abs() + mu[2].abs()),
        ),
    ]
}
