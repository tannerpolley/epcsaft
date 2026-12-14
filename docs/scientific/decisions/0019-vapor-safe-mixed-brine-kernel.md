---
status: accepted
date: 2026-12-14
---

# Vapor-safe mixed-brine kernels

Kind: scientific model admission.

## Choice and basis

The [settled design](https://github.com/tannerpolley/epcsaft/issues/600#issuecomment-7713928193)
and its [join](https://github.com/tannerpolley/epcsaft/issues/600#issuecomment-7714059093)
and [dry-vapor](https://github.com/tannerpolley/epcsaft/issues/600#issuecomment-7714151662)
amendments admit two explicit continuations of same-sign liquid mixing.
The legacy molality expression can diverge on drying and retain a chemical
potential in vacuum. Keep that expression, its declared slope and its
parameter identities unchanged for liquid controls.

[Kernel L and Kernel X](../../../engine/docs/equations.md#vapor_safe_ion_mixing)
share one fixed positive solvent mass-density scale per unordered like-ion
pair. Count the pair once and admit zero or more distinct opposite-sign
counter-ions with independent triples. L matches the liquid short-range
term through four derivatives at the transition. X tests a density response,
optionally with additive hard-sphere contact normalized at explicit reference
packing. Differentiate all mixture moments. At fixed ion concentrations both
short-range terms vanish as $O(r^4)$ on drying. At fixed composition the
pair and triple vanish as $O(\rho^5)$ and $O(\rho^6)$ in vacuum.

The optional [local unequal-charge correction](../../../engine/docs/equations.md#local_electrostatic_mixing)
uses the bulk constitutive permittivity of [ADR 0018](0018-unified-dielectric-gas-safe-born.md)
and the local ionic density under either screening law. Use the degree-nine
integral blend here and retain degree seven for the legacy reference slope.
At exact fourth-order joins withhold fifth energy derivatives. Preserve the
singular insertion status on the ion-free face.

## Limits

These alternatives require separate calibration and qualification on the
same refitted binary edges. Admission establishes neither brine accuracy
nor a molten-salt model. Composition-dependent hydration packing diameters
would invalidate the frozen packing bounds and are excluded. Temperature
and solvent-fraction coefficient laws are deferred.
