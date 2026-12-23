use super::*;

impl<S: Scalar> Molecule<S> {
    pub(super) fn diffusion(&self, t: S, rho: S, s: S, slots: &[S], five: bool) -> (S, S) {
        let c = S::from_f64;
        let r = c(3. / 8.) * (c(GAS_CONSTANT_J_PER_MOL_K / PI) * t / self.mass).sqrt()
            / (rho
                * c(PARTICLES_PER_MOL)
                * (self.d * c(ANGSTROM_M)).powi(2)
                * collision::omega11(t / self.energy));
        let switch = s.expm1() * s.powi(2);
        if five {
            (
                r / self.m.sqrt(),
                slots[0] + slots[1] * s + slots[2] * switch
                    - slots[3] * s.powi(4)
                    - slots[4] * s.powi(8),
            )
        } else {
            (r, slots[0] + slots[1] * switch + slots[2] * s.powi(3))
        }
    }
}
