use super::*;

impl<S: Scalar> Molecule<S> {
    pub(super) fn thermal(&self, t: S, s: S, slots: &[S]) -> (S, S) {
        let c = S::from_f64;
        let u = t / (self.m * self.energy);
        let kinetic = c(0.083235) * (t * self.m / (c(1000.) * self.mass)).sqrt()
            / (self.d.powi(2) * collision::omega22(t / self.energy));
        // R6.B2 122 uses the same mixture entropy in both contributions.
        let internal = c(1e-5)
            * self.m.powi(2)
            * self.d.powi(3)
            * self.energy
            * u
            * (c(-0.0167141) + c(0.0470581) * u)
            * (s + s).exp();
        let log = self.x * (slots[0] + slots[3] * s.powi(2))
            + self.y * (slots[1] * s - slots[2] * s.expm1());
        (kinetic + internal, log)
    }
}
