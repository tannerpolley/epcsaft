use crate::stage2::rows::Rows;
use epcsaft_core::{identity::exact_zero_dot, numerical_policy as policy};
use epcsaft_eq::{
    compile::CompiledSystem,
    driver::{AttemptKind, EquilibriumResult},
    inventory::*,
    math::*,
    problem::{SolvedStateObservableKind as K, solved_state_status_name},
    sensitivity::SolvedStateActionBatch,
    stability::StabilityReport,
    stoichiometry::*,
};

impl Rows<'_> {
    pub(super) fn indices(&mut self, key: &str, indices: &[usize]) {
        self.tag(&format!("{key}.size"), indices.len());
        for (i, &v) in indices.iter().enumerate() {
            self.tag(&format!("{key}.{i}"), v)
        }
    }
    pub(super) fn layout(&mut self, c: &CompiledSystem, inventory: bool) -> Result<(), String> {
        let l = c.layout();
        // C++ feasible describes generic Jacobian nullity, distinct from
        // Layout::feasibility(), which selects the optimization formulation.
        let y = c.generic_point().map_err(debug)?;
        let at = epcsaft_eq::rows::prepare_point(c, &y, Default::default()).map_err(debug)?;
        let mut j = Matrix::new(
            l.rows().len(),
            y.len(),
            epcsaft_eq::rows::jacobian_at(c, &at, false).map_err(debug)?,
        )
        .map_err(debug)?;
        for col in 0..j.cols() {
            let norm = j.column(col).into_iter().map(f64::abs).fold(0., f64::max);
            if norm != 0. {
                for row in 0..j.rows() {
                    j[(row, col)] /= norm
                }
            }
        }
        let rank = FullPivLU::factor(
            &j,
            LuControls {
                pivot_tolerance: f64::EPSILON * j.cols() as f64,
                residual_tolerance: policy::COMPOSITION_SUM_TOLERANCE.value,
            },
        )
        .map_err(debug)?
        .rank();
        self.tag("feasible", (rank == j.cols()) as usize);
        self.tag("rank", c.rank());
        self.tag("reaction_rank", c.stoichiometry().independent().rows());
        let a = c.inputs();
        let n = c.n_feed().len();
        let z: Vec<_> = a.species.iter().map(|s| s.charge).collect();
        let tol = policy::COMPOSITION_SUM_TOLERANCE.value;
        let lu = LuControls {
            pivot_tolerance: f64::EPSILON * n as f64,
            residual_tolerance: tol,
        };
        if inventory && !a.reactions.is_empty() {
            let count = a.reactions.len() + 1;
            let nu = Matrix::from_fn(count, n, |i, j| {
                a.reactions[i % a.reactions.len()].stoichiometry[j]
            });
            let aug = Stoichiometry::new(
                &nu,
                &z,
                StoichiometryControls {
                    lu,
                    charge_tolerance: a.policy.tolerances.reaction_charge,
                    zero_tolerance: tol,
                },
            )
            .map_err(debug)?;
            self.tag("augmented_reaction_count", count);
            self.tag("augmented_reaction_rank", aug.independent().rows())
        }
        self.tag("charge_rows", c.charge_row().iter().flatten().count());
        let charges: Vec<_> = z.into_iter().map(f64::from).collect();
        self.tag(
            "neutral_feed",
            exact_zero_dot(&charges, c.n_feed()).map_err(debug)? as usize,
        );
        for (i, r) in a.reactions.iter().enumerate() {
            self.tag(
                &format!("neutral_reaction.{i}"),
                exact_zero_dot(&charges, &r.stoichiometry).map_err(debug)? as usize,
            )
        }
        self.tag("variables", l.primal_size());
        self.tag("constraints", l.rows().len());
        self.vector("feed", c.n_feed(), "mol");
        self.vector("balance", c.balance(), "mol");
        for i in 0..c.b().rows() {
            self.vector(&format!("B.{i}"), c.b().row(i), "1")
        }
        for (i, b) in l.phases().iter().enumerate() {
            self.indices(&format!("phase.{i}.support"), &c.phases()[i].support);
            self.indices(
                &format!("phase.{i}.x"),
                &b.composition.clone().collect::<Vec<_>>(),
            );
            self.add(
                &format!("phase.{i}.amount"),
                0,
                "1",
                b.amount.map(|v| v as f64),
                "pinned",
            );
            self.tag(&format!("phase.{i}.volume"), b.volume.unwrap());
        }
        for (i, r) in l.rows().iter().enumerate() {
            self.tag(&format!("row.{i}.kind"), r.kind as usize);
            self.tag(&format!("row.{i}.phase"), r.phase);
            self.tag(&format!("row.{i}.index"), r.index);
        }
        if inventory {
            let bounds = inventory_bounds(
                Inventory {
                    balances: c.b(),
                    totals_mol: c.balance(),
                    feed_total_mol: c.feed_total(),
                    supported: &vec![true; n],
                },
                &(0..n).collect::<Vec<_>>(),
                Quantity::Amount,
                SimplexControls {
                    lu,
                    feasibility_tolerance: tol,
                    optimality_tolerance: tol,
                    ray_tolerance: tol,
                    row_scale_cap: tol.recip(),
                    max_iterations: policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize,
                },
            )
            .map_err(debug)?;
            for b in bounds.bounds {
                let k = format!("bound.{}", b.species);
                let max = b.maximum.map_err(debug)?;
                self.chunks(&format!("{k}.status"), "optimal");
                self.val(&format!("{k}.maximum"), max.value, "mol");
                self.vector(&format!("{k}.witness"), &max.witness, "1");
            }
        }
        Ok(())
    }
    pub(super) fn phases(&mut self, k: &str, r: &EquilibriumResult, envelope: bool) {
        let s = r.state.as_ref();
        self.add(
            &format!("{k}T"),
            0,
            "K",
            s.map(|p| p.temperature),
            "no_state",
        );
        self.add(&format!("{k}P"), 0, "Pa", s.map(|p| p.pressure), "no_state");
        let phases = s.map_or(&[][..], |p| &p.phases);
        let rho: Vec<_> = phases.iter().map(|p| p.volume.recip()).collect();
        if envelope {
            self.vector(&format!("{k}rho"), &rho, "mol_per_m3")
        } else {
            self.vector(
                &format!("{k}amount"),
                &phases.iter().map(|p| p.amount).collect::<Vec<_>>(),
                "mol",
            )
        }
        self.vector(
            &format!("{k}x"),
            &phases
                .iter()
                .flat_map(|p| p.composition.iter().copied())
                .collect::<Vec<_>>(),
            "1",
        );
        if !envelope {
            self.vector(&format!("{k}rho"), &rho, "mol_per_m3")
        }
    }
    pub(super) fn state(&mut self, k: &str, r: &EquilibriumResult) {
        self.tag(&format!("{k}success"), r.success as usize);
        self.tag(
            &format!("{k}candidate"),
            if r.success {
                4
            } else if r.unstable {
                2
            } else if r.state.is_some() {
                1
            } else {
                0
            },
        );
        let status = if r.success {
            if r.attempts
                .last()
                .is_some_and(|a| a.kind == AttemptKind::Newton)
            {
                "NEWTON_CONVERGED"
            } else {
                "SUCCESS"
            }
        } else {
            "FAILED"
        };
        self.chunks(&format!("{k}status"), status);
        if !r.success {
            self.chunks(&format!("{k}cause"), &debug(&r.failure))
        }
        self.add(
            &format!("{k}requested_tolerance_met"),
            0,
            "1",
            (!r.raw_residuals.is_empty()).then_some(f64::from(r.requested_tolerance_met)),
            "no_residual",
        );
        self.phases(k, r, false);
        for (name, v) in [
            ("residual", &r.raw_residuals),
            ("classified", &r.classified_residuals),
        ] {
            self.tag(&format!("{k}{name}.size"), v.len());
            for (i, &x) in v.iter().enumerate() {
                self.val(&format!("{k}{name}.{i}"), x, "1");
                // Both row sets target zero in reduced equilibrium coordinates.
                self.1.last_mut().unwrap().natural_scale = Some(1.);
            }
        }
        let solid = r.solid_candidate.as_ref();
        let rows = solid.map_or(&[][..], |s| &s.rows);
        self.indices(
            &format!("{k}present"),
            &r.active_solids
                .iter()
                .map(|&x| x as usize)
                .collect::<Vec<_>>(),
        );
        self.indices(
            &format!("{k}weak"),
            &(0..rows.len())
                .map(|i| usize::from(solid.is_some_and(|s| s.weak.iter().any(|w| w.solid == i))))
                .collect::<Vec<_>>(),
        );
        self.vector(
            &format!("{k}solid"),
            &rows.iter().map(|s| s.amount_mol).collect::<Vec<_>>(),
            "mol",
        );
        self.vector(
            &format!("{k}SI"),
            &rows
                .iter()
                .map(|s| -s.affinity / std::f64::consts::LN_10)
                .collect::<Vec<_>>(),
            "1",
        );
        for i in 0..rows.len() {
            let ties = r
                .tie_groups()
                .iter()
                .find(|t| t.solid == i)
                .map_or(&[][..], |t| &t.tied_with);
            self.tag(&format!("{k}ties.{i}.size"), ties.len());
            for (j, &t) in ties.iter().enumerate() {
                self.chunks(
                    &format!("{k}ties.{i}.{j}"),
                    &r.compiled.inputs().solids[t].dissolution.name,
                )
            }
        }
    }
    pub(super) fn trials(&mut self, r: &StabilityReport, parent: Option<&CompiledSystem>) {
        self.tag("completed", r.completed as usize);
        self.tag("descent", r.descent() as usize);
        self.tag("trials", r.trials.len());
        for (i, t) in r.trials.iter().enumerate() {
            self.chunks(&format!("trial.{i}.evidence"), &t.evidence);
            self.vector(&format!("trial.{i}.x"), &t.composition, "1");
            self.tag(&format!("trial.{i}.resolved"), t.resolved_descent as usize);
            let coincident = t.present_phase_comparisons.iter().any(|d| {
                d.composition_max_distance.max(d.volume_log_distance)
                    <= policy::PHASE_COINCIDENCE_DISTANCE.value
            });
            // A parent tie can skip the optional donor search. Preserve
            // that absence, including its position in the ordered manifest.
            if let Some(c) = parent
                && !t.quantities.contains_key("donor_capacity_mol")
                && !t.resolved_descent
                && coincident
                && t.composition == c.feed_composition()
                && t.quantities["tpd_over_rt"].abs()
                    <= t.quantities["numerical_plane_value_error_over_rt"]
            {
                self.add(
                    &format!("trial.{i}.donor_capacity_mol"),
                    0,
                    "mol",
                    None,
                    "unresolved_parent_tie",
                );
            }
            for (name, &v) in &t.quantities {
                if matches!(
                    name.as_str(),
                    "tpd_over_rt" | "donor_capacity_mol" | "split_delta_g_over_rt"
                ) || name.contains("_withdrawal_mol")
                {
                    self.val(
                        &format!("trial.{i}.{name}"),
                        v,
                        if name.contains("_mol") { "mol" } else { "1" },
                    );
                    // A trial returning to its parent has TPD / RT = 0.
                    if name == "tpd_over_rt" && coincident {
                        self.1.last_mut().unwrap().natural_scale = Some(1.);
                    }
                }
            }
        }
    }
    pub(super) fn batch(&mut self, key: &str, b: &SolvedStateActionBatch) {
        for (i, r) in b.results.iter().enumerate() {
            let k = format!("{key}.{i}");
            let why = solved_state_status_name(r.status);
            self.tag(&format!("{k}.status"), r.status as usize);
            self.tag(&format!("{k}.kind"), r.observable.kind as usize);
            let u = match r.observable.kind {
                K::PhaseMolarDensity => "mol_per_m3",
                K::PhaseAmount => "mol",
                K::EquilibriumIsobaricHeatCapacity => "J_per_mol_K",
                _ => "J_per_mol",
            };
            self.add(&format!("{k}.value"), 0, u, r.value, why);
            self.add(&format!("{k}.action"), b.order as u8, u, r.action, why);
        }
    }
}
pub(super) fn debug(e: impl std::fmt::Debug) -> String {
    format!("{e:?}")
}
