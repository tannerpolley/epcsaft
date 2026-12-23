# Classical density functional theory companion

The proposed `epcsaft-dft` package is separately versioned and depends on a
matching Rust Engine revision. Engine has no companion workspace member, FFT
or grid dependency. Exchange uses the Rust calculation contracts without a
new private ABI. No companion solver ships with Engine.

## Homogeneous exchange

Bind each calculation to the immutable model fingerprint, ordered component
and association-site identities, physical constants, SI units and chemical
potential gauge. Supply temperature in K, bulk reservoirs in that gauge,
positive local partial molar densities in mol/m³ and requested supported
directions in the same order. Reject mismatched metadata and unavailable
actions. A grid point need not satisfy the reservoir pressure.

Use [the planar bulk convention](../equations.md#planar_bulk_potential)
from `epcsaft-props/src/interfacial/bulk.rs` and its exact homogeneous actions.
For local density vector $r$, recover $f$ in J/m³, $\mu=\nabla_r f$ in J/mol,
$H=\nabla_r\mu$ in J m³/mol² and $P=r^T\mu-f$ in Pa. The ideal mixing
reference is 1 mol/m³ throughout. List every local EOS contribution replaced
by a nonlocal term. For example, subtract the local hard-sphere contribution
and its actions before adding the corresponding fundamental measure theory
(FMT) functional. Apply the same accounting to chain and dispersion terms
where replaced.

## Companion responsibilities and acceptance

The companion owns 1D and 3D fields, FMT weights, nonlocal PC-SAFT functionals,
convolutions, walls, pores, adsorption, wetting, electrostatic boundary
conditions and minimization. Charged fields require a separate electrostatic
functional. Equipment transport, coalescence and contact-angle models remain
downstream.

Before release, recover the homogeneous free energy, chemical potentials and
pressure in a uniform field and recover the bulk Hessian at zero wave number.
Check units and invariance under simultaneous component and site permutations.
Verify that Engine alone still builds, installs and runs unchanged.
