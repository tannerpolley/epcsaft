# Joback ideal-gas heat capacity estimates

Use this local fallback for a species without suitable source-backed ideal-gas
calorics. The estimator writes one schema-1 polynomial payload for explicit
selection with `epcsaft.ThermochemistryPacket`. It creates a new file and
refuses an existing output path. The NASA Glenn catalog remains a separate
source selection.

From the repository root, acetone can be entered as two methyl groups (1) and
one nonring ketone group (24).

```sh
.venv/bin/python data/tools/estimate_joback_cp.py acetone \
    build/ideal-gas-cp-polynomial-records.json --groups '{"1":2,"24":1}'
```

Use `--smiles 'CC(=O)C'` in place of `--groups` for automatic fragmentation
with optional RDKit. The [group table](../tools/joback_cp_groups_v1.csv)
lists the IDs, Cp contributions, and SMARTS patterns for the supported subset.
Explicit counts are positive integers keyed by group ID. The caller supplies
the complete partition in that mode. Group 34 has no published Cp contributions.

Automatic fragmentation supports saturated carbon groups, unsaturated carbons
in a single carbocyclic ring, carbon-bound halogens, alcohols, phenols and
ketones. The SMARTS restrict oxygen and halogen attachment to supported
environments. Each heavy atom must belong to exactly one match and each match
must have the group's hydrogen count. Symmetry-equivalent matches on the same
atom set are counted once. An overlap, an uncovered atom, a disconnected
fragment, a charged atom, an isotope, a radical or an unsupported ring causes
a `JobackRefusal` in Python and a diagnostic with exit status 2 in the CLI.
Separate explicit hydrogen atoms also cause a refusal. Explicit group counts
work without RDKit.

## Correlation and reference

Equation (9) and Table III (pp. 236–237) give the following molar gas heat
capacity in J/(mol K). Here T is absolute temperature in K and nᵢ is the
count for group i. [Joback and Reid (1987), Chem. Eng. Commun. 57, 233–243](https://doi.org/10.1080/00986448708960487)

```text
Cp(T) = (Σ n_i a_i - 37.93) + (Σ n_i b_i + 0.210) T
      + (Σ n_i c_i - 3.91e-4) T² + (Σ n_i d_i + 2.06e-7) T³
```

The tool shifts the polynomial to ascending powers of (T − 298.15 K)
for the Engine. The record declares 298 K < T < 1000 K as the estimator's
evaluation domain using the open endpoints of the Engine polynomial format
(Joback and Reid, p. 238, describe the source correlation from 273 K to
about 1000 K).
The Engine evaluates Cp and integrates H and S, including the ideal-gas
pressure correction to S.

The reference is 298.15 K and 1 bar. By default H and S are assigned sensible
zeros at that state. Supply `--reference-h` in J/mol,
`--reference-s` in J/(mol K), and `--reference-source` together to use
independently sourced anchors. The source description should identify the
reference basis, including the formation-enthalpy and entropy conventions
when needed for reactive calorics. The estimator only estimates Cp.

Each record carries `estimated` provenance, the estimator version, group counts,
the SHA-256 of the exact group table read, the input mode and the reference
choice. SMILES records also carry the RDKit version.

The four Cp columns were checked against the MIT-licensed `JOBACK_GROUPS`
table, source SHA-256
`3e844f8bf69a324bfb49461575ce9c59393b2c746cd85ba98c794e0b1857089d`.
The versioned table retains that source's indexing and adapts a subset of its
SMARTS. [Thermo 0.6.0](https://github.com/CalebBell/thermo/blob/2fba7067a3ba95ba3cc9318345d2251107bdc3d7/thermo/group_contribution/joback.py)
· [MIT notice](../tools/joback_cp_groups_v1.LICENSE)

## Qualification examples

Table IV of the 1987 paper gives four ring =CH groups, two substituted ring
carbons and two chlorines for p-dichlorobenzene. Table III lists the chlorine
c contribution as 1.87 × 10⁻⁴. Table IV uses 1.874 × 10⁻⁴.
Using the Table IV chlorine value reproduces Table V
to its printed precision at 298, 400, 800 and 1000 K. The estimator follows
Table III. At 800 K it gives 206.32 J/(mol K), compared with the paper's
206.8 J/(mol K) worked estimate and its 210.7 J/(mol K) experimental value.
The paper's Table IX reports a mean absolute error of 5.9 J/(mol K) and a
standard deviation of 8.4 J/(mol K) for 28 compounds at 298 and 800 K.

Acetone provides a gas-data comparison on the same temperature basis using
Chao's 1 bar recommended Cp values. The reported uncertainty at
298.15 K is 0.11 J/(mol K). The 500 K and 800 K entries carry no individual
uncertainty. [NIST Chemistry WebBook](https://webbook.nist.gov/cgi/cbook.cgi?ID=C67641&Mask=1#Thermo-Gas)

| Temperature (K) | Joback | Chao | Joback minus Chao |
| ---: | ---: | ---: | ---: |
| 298.15 | 74.97 | 75.02 | −0.05 |
| 500 | 109.70 | 108.08 | +1.62 |
| 800 | 146.86 | 145.00 | +1.86 |

All three Cp columns are in J/(mol K). The comparisons describe these
examples. Agreement for other compounds depends on their chemistry and the
available source evidence.
