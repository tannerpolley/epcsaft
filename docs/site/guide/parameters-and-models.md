# Parameters and models

A parameter set declares the physical model as well as its numbers. Select
species, parameter source and version, model families, association sites and
unlike pairs before constructing a model. The Engine does not select physics
from an application name. The
[water notebook](../examples/parameters-and-water-state.ipynb) demonstrates a
published source selection; the [parameter algorithm](../theory/algorithms.md#alg-parameters)
and [EOS conventions](../theory/eos.md) define the units and model terms.

## Select source records

`Parameters.from_json` reads a parameter document with an optional component
selection. `Parameters.from_packets` combines named component selections from
versioned packets below a supplied directory. `parameter_document` exposes the
combined document before native construction. These calls are documented in
[parameter inputs](../api/parameters.rst).

Search the [0.1.0 component index](https://github.com/tannerpolley/epcsaft/blob/v0.1.0/data/docs/parameter-index.md)
by component name, then use the packet ID and version as `packet/version`.
Copy the exact `component_id` values from the index or the packet's
`parameters/parameters.json` (`components[].component_id`). A missing name
raises `ParameterError` and identifies the packet. Keep the selected packet versions,
component order, source locators and caller overrides with the calculation.
A combined document retains materialization source information. A successful
load establishes mathematical admission, not the validity of extrapolation.

| Quantity | Input unit |
|---|---|
| Segment count, unlike `k_ij` and `l_ij` | dimensionless |
| Segment and ionic diameters | Å |
| Dispersion and association energy divided by Boltzmann's constant | K |
| Association volume | dimensionless |
| Molar mass | kg/mol |
| State pressure and molar density | Pa and mol/m³ |

Source conversions must be explicit. The parameter reader and native builder
check the declared units; do not silently treat an Å coefficient as metres.

## Combine model choices deliberately

Packet combination refuses conflicting base, electrolyte, permittivity or
polar choices. A component without association sites can join a general-site
association model, but arbitrary model conflicts are not resolved by taking
the first source. Selecting two copies of the same component is also refused.

Sites and their interaction edges are explicit. A missing cross-association
edge is not permission to invent one. Declare the intended edge or the
source's deliberate omission. Unlike-component `k_ij` and `l_ij` overrides
refer to two selected, distinct components. A constant override replaces that
pair's corresponding temperature law as well as its constant coefficient.
Keep a caller override labelled as an assumption or a fitted value.

See the [ammonia parameter combination](../examples/index.md#ammonia-parameter-combination)
for an explicit combined declaration.

Use `epcsaft.association_schemes.scheme` to construct explicit topology
for one component from the bonding types in Table VII.
[Huang and Radosz (1990)](https://doi.org/10.1021/ie00107a014)

| Scheme | Site types and multiplicities | Self-association edge |
| --- | --- | --- |
| `1A` | One self-bonding site | Site to itself |
| `2B` | One donor, one acceptor | Donor to acceptor |
| `3B` | One site of the specified minority role, two of the other | Donor to acceptor |
| `4C` | Two donors, two acceptors | Donor to acceptor |

Pass the component ID, scheme name, association energy over Boltzmann's
constant (K), dimensionless association volume, a coefficient identity prefix,
and source provenance. For `3B`, specify `minority="donor"` or
`minority="acceptor"`. Extend the document's `topology.sites` and
`topology.edges` lists with the returned lists and select `general-site` as
the association model family. Declare cross-component edges separately.

## Construct and reuse the model

Use `Pure(parameters)` for exactly one component and `Mixture(parameters)` for
two or more. `Pure` fixes the composition at one and offers a saturation
problem declaration. Both copy their complete physical inputs into the native
model. Editing a Python input afterwards does not update a prepared model.
Construct a new model for a different parameter set.

Pass thermal records in component order when the requested outputs consume
them. Declare active parameters when requesting parameter actions; selecting
an active coordinate changes what is differentiated, not the physical source
record. See [states](states-and-properties.md),
[parameter estimation](parameter-estimation.md), and the
[model reference](../api/eos.rst).

## Choose electrolyte and polar terms by their equations

The EOS includes the declared hard-chain, dispersion and association terms,
and optional electrostatic and polar contributions. A dipole-dipole residual
term and a bulk-permittivity choice are distinct declarations. The
[EOS theory](../theory/eos.md) defines the admitted families and exclusions.
See [aqueous NaCl inputs](../examples/index.md#aqueous-nacl-inputs)
for the Held source selection.

Charged ordinary states must be electroneutral. Mathematical admission does
not establish parameter accuracy at a temperature, concentration or solvent
composition. Read the source's fit domain and retain unknown applicability
as unknown; the [limits](../limits.md) explain this distinction.

## Installed and downloaded packets

Builds from this source tree bundle 21 packets. These include
`feos-gross-sadowski-2001/1` for
nonassociating fluids, `feos-gross-sadowski-2002/1` for associating fluids,
and `feos-gross-sadowski-2002-binary/1` for nine binary interaction pairs.
Select `feos-gross-vrabec-2006/1` for 24 dipolar fluids or `feos-gross-2005/1`
for seven quadrupolar fluids. The bundle also includes `nasa-glenn-2002-ideal-gas/1` and
`nasa-glenn-2002-ideal-gas/2` for ideal-gas calorics, and
`nasa-cea-condensed-thermochemistry/1` for condensed thermochemistry.
Use `epcsaft.installed_packet_root()` for the installed packet directory.
A misspelled component name raises `ParameterError` that points to the valid names.

```{doctest}
>>> import epcsaft
>>> packets = epcsaft.installed_packet_root()
>>> ethanol = epcsaft.Parameters.from_packets(packets, [("feos-gross-sadowski-2002/1", ["ethanol"])])
>>> ethanol.component_ids
('ethanol',)
```

The same directory contains 13 solid packets covering 14 minerals in 12
PHREEQC packets and Ice Ih. Each stores its records in
`parameters/parameters.json`. Select the packet version and solid ID explicitly
when declaring a solid. The PHREEQC records use the infinite-dilution molality
standard and require separate aqueous parameters. The Ice Ih law uses pure
liquid water as its reference and applies at 272.15–273.16 K and 100–101.325 kPa.

| Packet | Solid IDs |
| --- | --- |
| `phreeqc-barite/1` | `barite` |
| `phreeqc-bischofite/1` | `bischofite` |
| `phreeqc-brucite/1` | `brucite` |
| `phreeqc-calcite/1` | `calcite` |
| `phreeqc-calcium-sulfates/1` | `anhydrite`, `gypsum` |
| `phreeqc-celestite/1` | `celestite` |
| `phreeqc-gaylussite/1` | `gaylussite` |
| `phreeqc-halite/1` | `halite` |
| `phreeqc-pirssonite/1` | `pirssonite` |
| `phreeqc-portlandite/1` | `portlandite` |
| `phreeqc-sodium-sulfates/1` | `mirabilite`, `thenardite` |
| `phreeqc-sylvite/1` | `sylvite` |
| `iapws-2009-ice-ih/1` | `ice-ih` |

The PHREEQC extracts retain the USGS User Rights Notice and describe the
changes in each manifest. The Ice Ih manifest credits the International
Association for the Properties of Water and Steam and identifies the separate
heat of fusion and molar mass sources. The bundle excludes the Held electrolyte
parameters. The halite and sylvite records alone cannot model aqueous NaCl/KCl.

Use `epcsaft.find_packets("XLYOFNOQVPJJNP-UHFFFAOYSA-N")` to list
the installed water parameterizations. For a checkout or extracted source
release, call `epcsaft.find_packets("water", root="data/packets")`.
Search by exact name, synonym, formula, CAS number, whole InChIKey or SMILES.
Names ignore case and whitespace. Formulas preserve element-symbol case and
ionic charge, so `Ca2+` and `Ca+2` find calcium ions. Search individual ions
for an electrolyte.

Literal SMILES lookup preserves case and trims leading and trailing whitespace.
`epcsaft.find_packets("CCO")` finds ethanol in both the
`feos-gross-sadowski-2002/1` and `feos-gross-sadowski-2002-binary/1` packets. Install
`epcsaft[structure]` to compare canonical isomeric SMILES, for example
`epcsaft.find_packets("OCC", structure=True)`. This mode preserves isotopes,
stereochemistry, charge and fragments. It raises `ValueError` for malformed
queries. A different valid structure such as dimethyl ether (`COC`) does
not match ethanol.

Each row gives the packet version, component ID, source citations and
intended use. `loadable` reports whether that component alone passes
`Parameters.from_packets`, and `load_refusal` gives the loader's message for
a historical document it cannot admit. A successful trial establishes
single-component admission. Review the packet's description and fit domain
before selecting a mixture. Pass the chosen version and component IDs
explicitly to `Parameters.from_packets`.

A result with no matches is empty, and its `message` may suggest close
identifiers. With a packet root that lacks the adjacent `packet-index.json`,
only identifiers carried in those packets are searchable. Pass an explicit
root when the installation contains no bundled packets.

### Construct by name or CAS number

Choose an exact packet version. Each identifier must match a single record
in that version. The constructors preserve the order you give them.

```{doctest}
>>> import epcsaft
>>> water = epcsaft.Pure.from_name("water", packet="feos-gross-sadowski-2002/1")
>>> mixture = epcsaft.Mixture.from_names(["cyclohexane", "67-56-1"], packet="feos-gross-sadowski-2002-binary/1")
>>> mixture.component_ids
('cyclohexane', 'methanol')
>>> mixture.packet_provenance[0]["packet"]
'feos-gross-sadowski-2002-binary/1'
```

For a local catalog, pass `root=` pointing to its packets directory. To use
multiple versions, pass one `packet/version` per name in `packet=` and keep
each version's components together. Use resolved component IDs for
`k_ij` and `l_ij` overrides. The same admission checks as
`Parameters.from_packets` reject conflicting choices and missing required
interactions. A zero interaction must be declared explicitly when required.

Each `packet_provenance` record lists the packet version, component IDs,
source citations and applicability domains. Its `packet_fingerprint` is the
recorded value from the adjacent `packet-locks.json`, or `None` without a
matching lock. It identifies the source packet before overrides. The loader
does not recompute the digest of local files.

For other packets, download the [matching source release](https://github.com/tannerpolley/epcsaft/releases)
and pass its `data/packets` directory to `Parameters.from_packets`. The
[NaCl quickstart](../quickstart.md#aqueous-nacl-activity) extracts one packet
from the 0.1.0 archive. Each packet's `packet.toml` and any
`parameters/LICENSE-NOTICE.md` state its use terms.

The source archive omits the Esper 2023 pure-component (`feos-esper-2023/1`) and
Rehner 2023 binary (`feos-rehner-2023/1`) packets because their use basis is
CC BY-NC 4.0, which permits noncommercial use only. Rebuild them from their
original FeOs distribution,
[feos-org/feos `parameters/pcsaft` at commit `af84e3f9`](https://github.com/feos-org/feos/tree/af84e3f9da2fac2d102d449cd07cbbb48237617b/parameters/pcsaft),
by running this from the extracted source root:

```bash
bash data/tools/restore_feos.sh
```

It downloads `gross2001.json`, `gross2002.json`, `esper2023.json` and
`rehner2023_binary.json` at that commit, refuses any file whose SHA-256 differs
from the pinned value, writes the four `feos-*/1` packets under `data/packets`
and regenerates `data/docs/parameter-index.md`. The Esper and Rehner packet
tests skip until this step has run. Cite the parameter sources:

- Esper, T.; Bauer, G.; Rehner, P.; Gross, J. PCP-SAFT Parameters of Pure
  Substances Using Large Experimental Databases. *Ind. Eng. Chem. Res.* **2023**,
  DOI [10.1021/acs.iecr.3c02255](https://doi.org/10.1021/acs.iecr.3c02255).
- Rehner, P.; Bardow, A.; Gross, J. Modeling Mixtures with PCP-SAFT: Insights
  from Large-Scale Parametrization and Group-Contribution Method for Binary
  Interaction Parameters. *Int. J. Thermophys.* **2023**, DOI
  [10.1007/s10765-023-03290-3](https://doi.org/10.1007/s10765-023-03290-3).

Selection and mathematical
admission do not establish a fit range or validate an extrapolation.

The `polar` choice defaults to `none`. Select `dipole-dipole` for DD,
`quadrupole-quadrupole` for QQ or `dipole-quadrupole` for the neutral
sum of DD, QQ and DQ. Combined models require `dipole_moment` (debye),
`quadrupole_moment` (debye Å), `dipole_count` and `quadrupole_count`
(dimensionless) on every component. Set missing
roles to zero. Set `dipole_chain_policy` on the polar record to
`cap-mixed-at-two` (the DD-only default) or `require-at-most-two` to reject
long dipoles. DQ always caps each carrier before mixing in its integrals.
QQ remains uncapped.

Optional dimensionless `k_ij_qq` and `k_ij_mu_q` correct only the matching
unlike second-order terms. Declare a zero to fit a correction from zero.
Dispersion `k_ij` overrides preserve these independent constants. Gross's
mixing rule is unsuitable for real mixtures with more than one quadrupolar
component. The [EOS theory](../theory/eos.md) describes the contribution.

## Caloric data availability

The installed FeOs packets supply residual EOS parameters and omit ideal-gas
thermal records. The downloadable Held, Cameretti and Sadowski NaCl packet
also omits them. Total enthalpy requires an ideal-gas thermal record for each
component. The [propane quickstart](../quickstart.md#pure-propane-saturation)
shows the returned `MissingRecord` and `None` for total enthalpy.

The bundled `nasa-glenn-2002-ideal-gas/1` packet supplies NASA9 ideal-gas
records at 1 bar for 17 species, including benzene and toluene. Construct
`ThermochemistryPacket` from its `parameters/nasa9-records.json` and call
`select` with the same ordered species IDs as the EOS parameters. The
[methane caloric example](../examples/methane-caloric-properties.ipynb)
shows how to attach the methane record and read total and residual properties.

`nasa-glenn-2002-ideal-gas/2` expands the ideal-gas catalog to 1,269 NASA9
records. `nasa-cea-condensed-thermochemistry/1` contains 834 source records
for condensed products and reactants. Select ideal-gas calorics from one of the
ideal-gas packets.

For caller-supplied curves, `ThermochemistryPacket` also reads version 1
`ideal-gas-cp-correlation-records` JSON. Choose `planck-einstein` for
`IdealOscillatorSum` or `wilhoit-rmg` for `IdealScaledPolynomial`. Each
interval declares its endpoints, their inclusion flags, and enthalpy and
entropy at a reference temperature it owns. Use the packet pressure as
the source pressure. See the [packet contract](https://github.com/tannerpolley/epcsaft/blob/main/data/docs/packet-contract.md#ideal-gas-heat-capacity-correlations)
for coefficient order and units. Neither form supplies a formation reference.

## Parameter domain warnings

A completed state, property evaluation or equilibrium solve emits one
`epcsaft.DomainWarning` if its temperature, pressure or composition exceeds a
declared parameter bound. Bounds are inclusive, including single-point bounds.
Unknown domains contribute no bounds. The values returned by the calculation
are unchanged.

A temperature or pressure bound is checked when a record the model uses cites
its domain: a component, pair or model coefficient, a correlation term, an
association site or edge, or a model family such as the Born term. Components
left out of a selection, pair values replaced by `k_ij` or `l_ij`, and fields the
Engine does not read contribute no bounds. A domain that no record cites applies
to the whole document.

`from_packets` records the supplying packet in each citation, so packets that use
one domain ID keep their own bounds. It takes bounds from `packet.toml` and adds
the temperature and pressure bounds stated only in `parameters.json`; composition
bounds come from `packet.toml` alone. If packets share a model family or model
coefficient, the first packet that declares it supplies its citations.
The document's own bounds take precedence over inherited records with the same ID.
A combined document saved before citations named their packet must be rebuilt
from the source packets to report the inherited bounds its records cite.

When a bound is exceeded, `result.domain_violations` holds records with `variable`, `value`, `bound`,
`side`, `packet` and `domain_id`. Temperature is in kelvin, pressure in pascal
and composition retains its declared basis. The report uses the pressure
specified or evaluated by the call. The fields `row` and `phase` give
zero-based positions in batch and equilibrium results. Continuation and segment
rows count states in order: accepted states, critical points, auxiliary states,
rejected states, and each event's before and after centers (only entries that
retain a state advance the row).
For an explicit check, use
`mixture.outside_domains(x, T=298.15, P=100000)`. To raise the warning as an
exception, use `warnings.filterwarnings("error", category=epcsaft.DomainWarning)`.
