# Paired property timings

Prepare both Python environments first. Run the control on the same host and
CPU as the comparison, using the same checkout and unchanged prepared A.

```sh
tools/time-key-properties A A --pairs 1 --out build/property-control
tools/time-key-properties A B --pairs 1 --out build/property-comparison \
  --control build/property-control/summary.json
```

A and B can name interpreters, virtual environments or prepared roots accepted
by the Engine identity tool. Use new or empty output directories. Each worker
checks Engine provenance against its prepared identity, including the
source checkout and build fingerprint for editable installs or the source
archive and wheel or Conda digest for packaged runs. The controller compares the loaded image hashes and
source records with an independent probe and records packet and harness hashes.
Linux runs hold the shared timing lock and use taskset on one CPU with nice +10.
OpenMP, OpenBLAS, MKL and native batch workers use one thread.

## Work and value gates

The [fixture](fixtures/property-workloads.json) fixes packet versions, component
order, mole fractions, temperature in K, pressure in Pa and density in mol/m³.
Methane–ethane exercises both root branches. Acetone, supercritical carbon
dioxide and water exercise dipoles, quadrupoles and association. Each runs one
pressure state, one density state and a two-row density batch. Aqueous NaCl
uses a pressure state and the 1 mol/kg mean molal activity coefficient relative
to infinite dilution in water, keeping the packet at 298.15 K and 1 bar.

An untimed traced replay counts density solves, evaluations and iterations per
workload. Solve counts must match. Evaluations and iterations may decrease in
B and must repeat exactly in A=A. These are density counters only. The gate
checks finite density, pressure, residual Helmholtz energy, residual Cp and Cv
and the salt coefficient where requested. Each difference must be at most
1e-12 times the larger absolute value, with exact agreement at zero. Missing
rows, failed roots, changed timed values within an arm or incomplete work fail.
All cases pass replay comparison before timing begins.

## Reading summary.json

One warmup block per arm precedes each case. Each pair has AB and BA blocks,
each sample covering eight workload repetitions including Python calls and
result extraction. Model construction, tracing and IPC are excluded. For wall
and process CPU seconds the report retains raw samples and each arm's median
and range. It averages the two 100 × (B/A − 1) changes per pair and reports
their median, range and median absolute deviation. Zero lies within spread
when the median magnitude is no larger than the maximum deviation from it.

One pair checks execution only. Use at least five pairs on both runs to judge
noise. Inspect the control spread before interpreting a repeatable change.
Timing has no absolute ceiling here. A passing work and parity gate alone
establishes neither speed nor physical accuracy. Failed runs retain partial
evidence and exit nonzero.
