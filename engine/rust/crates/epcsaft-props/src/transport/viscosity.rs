use super::*;

impl<S: Scalar> Molecule<S> {
    pub(super) fn viscosity(&self, t: S, s: S, slots: &[S], segment: bool) -> (S, S) {
        let c = S::from_f64;
        let r = c(5. / 16.)
            * (self.mass * c(PARTICLE_THERMAL_ENERGY_J_PER_K / (PI * PARTICLES_PER_MOL)) * t)
                .sqrt()
            / ((self.d * c(ANGSTROM_M)).powi(2) * collision::omega22(t / self.energy));
        let r = if segment { r / self.m.sqrt() } else { r };
        let log = self.x * slots[0] + self.y * s * (slots[1] + s * (slots[2] + s * slots[3]));
        (r, log)
    }
}
