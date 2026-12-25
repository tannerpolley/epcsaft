//! Independent cage partition functions on a one-mole lattice water basis.
use crate::parameters::{positive, require};
use epcsaft_core::{Failure, Scalar};
use std::collections::BTreeMap;

#[derive(Debug, PartialEq, Clone)]
pub struct CageHydrateSpec {
    pub cages: Vec<CageSpec>,
}

#[derive(Debug, PartialEq, Clone)]
pub struct CageSpec {
    pub multiplicity_per_water: f64,
    pub guests: Vec<CageGuestOccupancy>,
}

#[derive(Debug, PartialEq, Clone, Copy)]
pub struct CageGuestOccupancy {
    pub species_index: usize,
    pub occupancy: GuestOccupancy,
}

#[derive(Debug, PartialEq, Clone, Copy)]
pub enum GuestOccupancy {
    Excluded,
    /// C(T) = (A/T) exp(B/T) in reciprocal Pa, on the closed interval.
    TwoParameter {
        a_k_per_pa: f64,
        b_k: f64,
        temperature_min_k: f64,
        temperature_max_k: f64,
    },
}

#[derive(Debug, Clone, Copy)]
pub enum GuestFugacity<S> {
    Absent,
    /// Natural logarithm of fugacity divided by 1 Pa.
    LogFugacity(S),
}

#[derive(Debug, Clone)]
pub struct CageState<S> {
    pub empty_fraction: S,
    /// In this cage's declaration order.
    pub guest_occupancies: Vec<S>,
}

#[derive(Debug, Clone)]
pub struct CageOccupancyEvaluation<S> {
    /// Dimensionless sum of log partition functions weighted by multiplicity.
    pub saturation_term: S,
    pub cages: Vec<CageState<S>>,
    /// In the first cage's declaration order, like the input fugacities.
    pub trapped_guest_moles_per_water: Vec<S>,
    pub hydration_number: Option<S>,
}

impl GuestOccupancy {
    /// ln(C / Pa⁻¹) on an admitted temperature interval.
    pub fn log_constant<S: Scalar<Real = f64>>(self, t: S) -> Option<S> {
        match self {
            Self::Excluded => None,
            Self::TwoParameter {
                a_k_per_pa, b_k, ..
            } => Some(S::constant(a_k_per_pa.ln()) - t.log() + S::constant(b_k) / t),
        }
    }
}

impl CageHydrateSpec {
    fn guest_positions(&self) -> Result<BTreeMap<usize, usize>, Failure> {
        require(!self.cages.is_empty(), "hydrate requires cages")?;
        let positions: BTreeMap<_, _> = self.cages[0]
            .guests
            .iter()
            .enumerate()
            .map(|(i, guest)| (guest.species_index, i))
            .collect();
        require(
            positions.len() == self.cages[0].guests.len(),
            "duplicate cage guest",
        )?;
        for cage in &self.cages {
            require(
                positive(cage.multiplicity_per_water),
                "invalid cage multiplicity",
            )?;
            let mut seen = vec![false; positions.len()];
            for guest in &cage.guests {
                let Some(&i) = positions.get(&guest.species_index) else {
                    return Err(crate::parameters::invalid("undeclared cage guest"));
                };
                require(!seen[i], "duplicate cage guest")?;
                seen[i] = true;
                if let GuestOccupancy::TwoParameter {
                    a_k_per_pa,
                    b_k,
                    temperature_min_k,
                    temperature_max_k,
                } = guest.occupancy
                {
                    require(
                        positive(a_k_per_pa)
                            && b_k.is_finite()
                            && positive(temperature_min_k)
                            && temperature_max_k.is_finite()
                            && temperature_min_k < temperature_max_k,
                        "invalid cage occupancy parameters",
                    )?;
                }
            }
            require(seen.into_iter().all(|v| v), "missing cage guest")?;
        }
        Ok(positions)
    }

    /// The caller supplies the complete set of eligible indices from the fluid model.
    pub fn validate_for_species(
        &self,
        lattice_water_index: usize,
        neutral_non_lattice_guests: &[usize],
    ) -> Result<(), Failure> {
        let mut positions = self.guest_positions()?;
        require(
            !positions.contains_key(&lattice_water_index),
            "lattice water cannot occupy a cage",
        )?;
        for index in neutral_non_lattice_guests {
            require(
                positions.remove(index).is_some(),
                "missing or repeated neutral guest",
            )?;
        }
        require(positions.is_empty(), "ineligible cage guest")
    }

    pub fn validate_temperature(&self, temperature_k: f64) -> Result<(), Failure> {
        require(positive(temperature_k), "invalid cage temperature")?;
        for guest in self.cages.iter().flat_map(|c| &c.guests) {
            if let GuestOccupancy::TwoParameter {
                temperature_min_k,
                temperature_max_k,
                ..
            } = guest.occupancy
            {
                require(
                    (temperature_min_k..=temperature_max_k).contains(&temperature_k),
                    "outside cage occupancy temperature interval",
                )?;
            }
        }
        Ok(())
    }

    /// Fugacities follow the first cage's guest order, including excluded guests.
    pub fn evaluate<S: Scalar<Real = f64>>(
        &self,
        temperature_k: S,
        fugacities: &[GuestFugacity<S>],
    ) -> Result<CageOccupancyEvaluation<S>, Failure> {
        let positions = self.guest_positions()?;
        self.validate_temperature(temperature_k.center())?;
        require(
            fugacities.len() == positions.len(),
            "wrong number of cage fugacities",
        )?;
        require(
            temperature_k.is_finite()
                && fugacities.iter().all(|f| match f {
                    GuestFugacity::Absent => true,
                    GuestFugacity::LogFugacity(x) => x.is_finite(),
                }),
            "nonfinite cage input",
        )?;

        let mut saturation_term = S::ZERO;
        let mut trapped = vec![S::ZERO; positions.len()];
        let mut cages = Vec::with_capacity(self.cages.len());

        for cage in &self.cages {
            let multiplicity = S::constant(cage.multiplicity_per_water);
            // The empty site has log weight zero. Factor out the largest weight
            // (including its derivative lanes), leaving an exact unit for log1p.
            let mut shift = S::ZERO;
            let mut pivot = None;
            let mut logs = Vec::with_capacity(cage.guests.len());
            for (j, guest) in cage.guests.iter().enumerate() {
                let f = fugacities[positions[&guest.species_index]];
                let log_weight = match (guest.occupancy.log_constant(temperature_k), f) {
                    (Some(log_c), GuestFugacity::LogFugacity(log_f)) => {
                        let u = log_c + log_f;
                        require(u.is_finite(), "nonfinite cage log weight")?;
                        if u.center() > shift.center() {
                            shift = u;
                            pivot = Some(j);
                        }
                        Some(u)
                    }
                    _ => None,
                };
                logs.push(log_weight);
            }
            let empty = (-shift).exp();
            let mut rest = if pivot.is_some() { empty } else { S::ZERO };
            let mut guest_occupancies = Vec::with_capacity(logs.len());
            for (j, log) in logs.into_iter().enumerate() {
                let weight = log.map_or(S::ZERO, |u| (u - shift).exp());
                if pivot != Some(j) {
                    rest += weight;
                }
                guest_occupancies.push(weight);
            }
            saturation_term += multiplicity * (shift + rest.log1p());
            let scale = (S::ONE + rest).recip();
            for (guest, theta) in cage.guests.iter().zip(&mut guest_occupancies) {
                *theta *= scale;
                trapped[positions[&guest.species_index]] += multiplicity * *theta;
            }
            cages.push(CageState {
                empty_fraction: empty * scale,
                guest_occupancies,
            });
        }
        let total = trapped.iter().fold(S::ZERO, |sum, &q| sum + q);
        let hydration_number = (total.center() > 0.0).then(|| total.recip());
        require(
            saturation_term.is_finite()
                && total.is_finite()
                && hydration_number.is_none_or(Scalar::is_finite),
            "nonfinite cage evaluation",
        )?;
        Ok(CageOccupancyEvaluation {
            saturation_term,
            cages,
            trapped_guest_moles_per_water: trapped,
            hydration_number,
        })
    }
}
