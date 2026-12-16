//! Bell and Deiters (2023), doi:10.1021/acs.iecr.2c02916.
//! Saturation starts for simple pure neutral PC-SAFT fluids only.

use super::table::{LOWER_TEMPERATURE, NODES, OFFSETS, SEGMENTS, W_EDGES};

// Upper limit verified for starts in ALG-EQUILIBRIUM, below the critical point.
const MAX_THETA: f64 = 0.999;

fn series(collection: usize, x: f64) -> f64 {
    let rows = &SEGMENTS[OFFSETS[collection]..OFFSETS[collection + 1]];
    // A shared endpoint belongs to the segment on its right.
    let row = &rows[rows.partition_point(|row| row[0] <= x) - 1];
    let u = (2.0 * x - row[0] - row[1]) / (row[1] - row[0]);
    let (mut a, mut b) = (0.0, 0.0);
    for &coefficient in row[3..].iter().rev() {
        (a, b) = (2.0 * u * a - b + coefficient, a);
    }
    u * a - b + row[2]
}

/// Critical T/(epsilon/k) for segment counts from 1 through 64.
pub fn critical_temperature(m: f64) -> Option<f64> {
    let edges = &W_EDGES[0];
    (1.0..=1.0 / edges[0])
        .contains(&m)
        .then(|| series(0, 1.0 / m))
}

/// Liquid and vapor molecular densities [rho N_A sigma³] in that order.
/// Returns no start outside the table's verified temperature and chain domain.
/// The caller is responsible for model eligibility.
pub fn superancillary_densities(m: f64, reduced_temperature: f64) -> Option<[f64; 2]> {
    let critical = critical_temperature(m)?;
    let [a, b] = LOWER_TEMPERATURE[0];
    let minimum = a.exp() * m.powf(b) * critical;
    let theta = (reduced_temperature - minimum) / (critical - minimum);
    if !(0.0..=MAX_THETA).contains(&theta) {
        return None;
    }

    let w = 1.0 / m;
    let interval = NODES.partition_point(|nodes| w > nodes[0]);
    let nodes = &NODES[interval];
    Some(std::array::from_fn(|phase| {
        let first = 1 + (2 * interval + phase) * nodes.len();
        let (mut numerator, mut denominator) = (0.0, 0.0);
        for (j, &node) in nodes.iter().enumerate() {
            let value = series(first + j, theta);
            let delta = w - node;
            if delta == 0.0 {
                return value;
            }
            let sign = if j % 2 == 0 { 1.0 } else { -1.0 };
            let scale = if j == 0 || j == nodes.len() - 1 {
                0.5
            } else {
                1.0
            };
            let weight = sign * scale / delta;
            numerator += weight * value;
            denominator += weight;
        }
        numerator / denominator
    }))
}
