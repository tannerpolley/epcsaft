//! Use the equilibrium driver's qualified state, including pinned incipient phases.
use super::*;
use epcsaft_eq::problem::{AmountKind, PhaseKind};
use equilibrium::solve::{CompiledSystem, EquilibriumResult, check, density};
use props::interfacial::{self as dgt, Direction, Endpoint, Limits};
use pyo3::exceptions::PyValueError;

record!(
    InterfaceDiagnostics,
    dgt::Diagnostics,
    [
        rank,
        eigenvalues,
        bulk_pressure_error,
        bulk_mu_error,
        bulk_energy_error,
        residual,
        min_pivot_ratio,
        backward_error,
        multiplier,
        end_slopes,
        first_integral,
        tensions,
        refinement,
        tail_error,
        mesh_error,
        action_error,
        tangent_mismatch,
        branch_difference,
        pin_error,
        off_grid_error,
        history,
        rejected_profiles
    ]
);
record!(
    InterfaceResult,
    dgt::Interface,
    [
        sigma,
        z,
        densities,
        support,
        endpoints,
        actions,
        diagnostics
    ]
);
#[pyfunction]
fn planar_interface(
    py: Python<'_>,
    compiled: &CompiledSystem,
    result: &EquilibriumResult,
    phases: [usize; 2],
    tangents: Vec<(Vec<f64>, Vec<f64>)>,
    intervals: usize,
    refinements: usize,
    tail_lengths: f64,
) -> Output {
    check(compiled, result)?;
    let c = &compiled.0;
    let r = &result.0;
    let bad = |s: &'static str| PyValueError::new_err(s);
    let model = c
        .model()
        .helmholtz()
        .ok_or_else(|| bad("a fluid EOS is required"))?;
    let state = r
        .state
        .as_ref()
        .filter(|_| r.success && !r.unstable)
        .ok_or_else(|| bad("qualified coexistence required"))?;
    if !c.inputs().reactions.is_empty() || !c.solids().is_empty() {
        return Err(bad("reactions and solids are unsupported"));
    }
    if matches!(
        r.topology_event,
        epcsaft_eq::driver::TopologyEvent::Coalescence(..)
    ) {
        return Err(bad("coalesced equilibrium endpoint"));
    }
    if phases[0] == phases[1]
        || phases
            .iter()
            .any(|&i| i >= state.phases.len() || i >= c.phases().len())
        || phases
            .iter()
            .all(|&i| c.phases()[i].kind == PhaseKind::Vapor)
    {
        return Err(bad("specify two distinct VLE or LLE phases"));
    }
    if phases
        .iter()
        .any(|&i| state.phases[i].amount <= 0. && c.phases()[i].amount != AmountKind::Pinned(0.))
    {
        return Err(bad("missing endpoint"));
    }
    let [left, right] = phases.map(|i| -> PyResult<_> {
        Ok(Endpoint {
            density: density(&state.phases[i]),
            composition: equilibrium::solve::mole_fractions(&state.phases[i])?,
        })
    });
    let ends = [left?, right?];
    let n = ends[0].composition.len();
    let mut directions = vec![];
    for (parameters, v) in tangents {
        if v.len() != 4 + 2 * n {
            return Err(bad("invalid endpoint tangent width"));
        }
        directions.push(Direction {
            temperature: v[0],
            pressure: v[1],
            parameters,
            density: [v[2], v[3 + n]],
            composition: [v[3..3 + n].to_vec(), v[4 + n..].to_vec()],
        });
    }
    let limits = Limits {
        intervals,
        refinements,
        tail_lengths,
    };
    let answer = py
        .detach(|| {
            dgt::planar_interface(
                model,
                state.temperature,
                state.pressure,
                ends,
                &directions,
                limits,
            )
        })
        .map_err(|e| match e {
            dgt::Error::Competing { gap, paths } => PyValueError::new_err((
                format!("competing constrained minima, scaled density gap {gap}"),
                paths.to_vec(),
            )),
            _ => PyValueError::new_err(format!("planar interface: {e:?}")),
        })?;
    answer.view(py)
}
pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<InterfaceDiagnostics>()?;
    m.add_class::<InterfaceResult>()?;
    functions!(m, planar_interface);
    Ok(())
}
