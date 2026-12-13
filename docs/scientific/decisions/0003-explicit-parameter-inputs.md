# Explicit physical parameter inputs

Kind: computational-architecture

Status: accepted; current interfaces and ownership reconciled 2026-09-06.

The Engine consumes explicitly supplied physical parameters and model choices.
Reusable packets and provenance belong to `data/`. An Engine distribution
may include redistribution-cleared packet versions, selected at build time
by exact version and fingerprint. Applications select the packet version,
ordered species, model, reference state and any overrides explicitly.
The runtime uses installed packet resources or a caller-supplied local root.

One native admission owner resolves units, ordered components, pairs, sites,
physical choices and applicability. Python maps those inputs. Missing required
physical information is an identified failure, not an inferred coefficient.
Parameter coordinates have one identity and order through EOS derivatives,
equilibrium actions and fitting. Active families require complete derivative
chains; declaring a coordinate does not establish support.

Physical parameter fingerprints identify normalized scientific values,
component order, options and validity. Source citations and packet membership
retain provenance separately; they do not select runtime physics. Native
behavior follows physical topology and declared formulations, never application,
source, component-name or fingerprint allowlists.

## Distribution scope adopted 2026-12-12

Under [#474](https://github.com/tannerpolley/epcsaft/issues/474), the Engine
may also bundle cleared versions of the USGS public-domain `phreeqc-*`
solid packets with their rights notice and modification history, and
`iapws-2009-ice-ih/1` with IAPWS attribution. The same explicit selection
and fingerprint rules apply. A packet name alone grants no clearance.
Exclude CC BY-NC Held, Esper and Rehner material and restricted derivatives
from redistribution. The BSD-3-Clause choice for `epcsaft` and `epcsaft-pse`
under [#476](https://github.com/tannerpolley/epcsaft/issues/476) leaves
third-party terms intact.

Defer lithium solids (C3) until a joint liquid model and redistribution
clearance are available. Aspen Plus parameter exchange (D2) awaits an
authorized vendor fixture for a named release.

[ADR 0006](0006-retire-residual-polar.md) retains the exclusions outside
the multipole admissions in ADRs 0011 and 0014. Historical loader names,
catalog migration records and previous package arrangements are recoverable
from this decision's Git history; they are not current callable requirements.
