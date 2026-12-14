# GC-PC-SAFT estimates

From the repository root, use an environment with the Engine installed.
Public source archives omit the FeOs group packets. Run
`bash data/tools/restore_feos.sh` to restore them from the pinned FeOs
revision and `python data/tools/validate_packets.py` to check the manifests and file hashes.
Repository setup runs both steps. The materializer itself works offline.

For example, save the following as `build/components.json`.

```json
{
  "ethanol": {"group_counts": {"CH3": 1, "CH2": 1, "OH": 1}, "phi": 1},
  "acetone": {"group_counts": {"CH3": 2, ">C=O": 1}, "phi": 1}
}
```

```sh
python -m data.tools.estimate_gc_pcsaft feos-rehner2023-homo rehner2023 build/components.json build/parameters.json
```

The output must be a new file. Read it with
`epcsaft.Parameters.from_json("build/parameters.json")`. In Python,
`data.tools.estimate_gc_pcsaft.estimate_parameters(table, rule, components)`
returns the same schema-1 dictionary for `epcsaft.Parameters.from_mapping`.
The optional keyword `root` is the Data directory containing `packets/` and
`packet-locks.json`. Component order follows the input object. Component
names are labels. Supply the molecular assignment yourself, using packet
identifiers and positive integer counts. Omit absent groups.

| Table (version 1) | Rule | Required inputs beyond group_counts |
| --- | --- | --- |
| feos-sauer2014-homo | sauer2014 | None |
| feos-rehner2023-homo | rehner2023 | phi equal to 1 for every molecule |
| feos-sauer2014-hetero | sauer2014 | Explicit unordered `bonds` as `[group_a, group_b, count]` triples |
| feos-rehner2023-hetero | rehner2023 | `phi` equal to 1 and explicit unordered `bonds` as `[group_a, group_b, count]` triples |
| tihic2008 | tihic2008 | molar_mass_kg_per_mol, one pure component only |
| nguyen-thi2005 | nguyen-thi2005 | molar_mass_kg_per_mol, two CH3 ends and optionally CH2 groups |

The tool checks the [packet manifest and lock](packet-contract.md) before
reading the groups. The document's `materialization[0]` retains the source
model, rule, ordered components, input declarations, packet identity,
fingerprint, file SHA-256 values, citations, use basis and cross-component
group pairs. Each group pair records its correction and origin, including
zeros for missing entries. Group names appear only in the evidence. The
Engine receives explicit molecular parameters, pair corrections and site
topology. Estimated values share the packet source. A supplied molar mass
retains its caller origin. The document conveys no redistribution clearance
beyond the source terms.

## Rules and limits

- [Sauer (2014)](https://doi.org/10.1021/ie502203w) and
  [Rehner (2023)](https://doi.org/10.1007/s10765-023-03290-3) use the
  [pinned FeOs homogeneous rules](https://github.com/feos-org/feos/blob/af84e3f9da2fac2d102d449cd07cbbb48237617b/crates/feos/src/pcsaft/parameters.rs).
  Sum group masses and segment counts by multiplicity. Sum the segment
  contributions to mσ³ and mε/k, then divide by molecular m and take
  the cube root for σ. Keep signed contributions, including `>C<`.
  Rehner Eq. 22 uses only the unit-φ prediction of Fig. 5. Sauer defines
  no φ. Rehner Eq. 24 averages unlike-component group corrections by
  count products, including unlisted pairs at zero. Sauer sets all to
  zero. Molecular size corrections are zero.
- Each molecule may have at most one occurrence of a polar or associating
  group. One group can supply both a dipole and multiple sites. Use that
  dipole in debye with dipole count one. FeOs donor–acceptor self edges
  supply the Wolbach–Sandler cross rule. Rehner acceptor-only sites have
  no self edge. Their explicit donor cross edges use mean energy and
  geometric mean volume, converted from the geometric to the arithmetic
  molecular diameter basis to preserve κσ³. The site provenance keeps
  the cross-only inputs even in a pure document.
- [Tihić (2008)](https://doi.org/10.1021/ie0710768), Eqs. 6–8 and
  Tables 2–3, adds the three printed columns by multiplicity, including
  signed second-order corrections. Supply the first-order groups and
  add each applicable correction with a positive count.
  The source model is sPC-SAFT. Only its pure-component equivalence
  applies here.
- [Nguyen Thi, Tamouza et al. (2005)](https://doi.org/10.1016/j.fluid.2005.10.009),
  Eqs. 6, 7 and 9 and Table 2, uses the sum of R, arithmetic mean of σ
  and geometric mean of ε/k by group count. The n-alkane fit spans
  C₂–C₁₀. Longer chains extrapolate. Unlisted pair corrections are
  explicitly zero. Ester assignments require the paper's Gubbins–Twu
  model and positional inputs. Earlier SAFT-0 and SAFT-VR tables cannot
  supply PC-SAFT estimates.

- For the heterosegmented tables (`feos-sauer2014-hetero` and
  `feos-rehner2023-hetero`), supply explicit `bonds` as unordered
  `[group_a, group_b, count]` triples in each component's `group_counts`
  declaration order, counting each physical bond once. The materializer emits
  one weighted group row per declared group (`m_alpha = n_alpha * m_group`),
  the segment-averaged molecular dipole projection, site-to-row ownership, and
  explicit cross-component group-pair records (including sourced zeros for
  unlisted pairs; same-component pairs are zero by construction and refused at
  admission). No structure inference, charge (pending the charged-group ADR 0016
  amendment), quadrupole, temperature-dependent group size, or pathway input is
  accepted. See [ADR 0016](../../docs/scientific/decisions/0016-segment-indexed-chain-kernel.md)
  and the [source audit](https://github.com/tannerpolley/epcsaft/issues/468#issuecomment-7568699232)
  for applicability and the separate heterogeneous conventions. Parameter
  agreement alone establishes no phase-equilibrium accuracy.
