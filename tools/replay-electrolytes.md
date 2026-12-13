# Local aqueous chloride replay

[Issue 474, C4](https://github.com/tannerpolley/epcsaft/issues/474#issuecomment-7668940834)
checks two separate liquid models at 1 bar. Run from an Engine source checkout
after [editable setup](../engine/README.md#checks). Keep all inputs and outputs
local under their respective terms. [ADR 0003](../docs/scientific/decisions/0003-explicit-parameter-inputs.md)
excludes these packets and restricted derivatives from redistribution.

Supply a packet root containing the locked versions below, a trusted local
validation checkout (snapshot 9cd296a23b6eeda966221353c403c18c05fbc50b,
nested under its Engine checkout), and a private CSV transcribed from
[Pitzer, Peiper and Busey, 1984](https://srd.nist.gov/JPCRD/jpcrd239.pdf).
The PDF SHA-256 is 7bd8ee6c2498b7442e5817c5d623522018aafdffc0c7bf6e8423ddd350a1c985.
The tool checks input hashes and loads Python declarations from that validation
checkout. Choose a new output directory for each run.

~~~sh
.venv/bin/python -B tools/replay-electrolytes.py --packets data/packets \
  --validation "$VALIDATION" --ppb "$PPB_CSV" --out build/c4/replay
(cd engine && ../.venv/bin/python -m pytest -q tests/eos/test_activity.py::test_nacl_temperature_refit_binary_selection \
  tests/eos/test_nacl_cross_check.py::test_retained_nacl_liquid_properties)
~~~

To reproduce the private CSV, use ASCII with LF after each line, no quotes
and this header.

`temperature_K,molality_mol_kg,gamma_pm_m,phi_1,rho_g_per_cm3,source_locator`

Use the 12 printed temperatures from 0 through 100 °C including 25 °C in
ascending order. Within each, read the six integer columns from 1 through
6 mol/kg water in ascending order. Write temperature in kelvin to two
decimals, molality as an integer, molal γ± and Φ to three decimals, and
density in g/cm³ to five decimals. Use the printed values in Tables A-8,
A-9 and A-15 (pp. 53, 59 and 84) with the leading zero for values below
one. End each row with the literal `PPB 1984 A-8/A-9/A-15 1 bar`.

## Reading the comparisons

- `refit.csv` uses held-2014-nacl-temperature-refit/1 unchanged. The Engine
  evaluates the centered quadratic Na–water interaction and Malmberg–Maryott
  permittivity at the requested state. The packet provenance identifies the
  42 training and 30 interpolation rows from fits/2026-nacl-temperature-refit.
  Only γ± entered that fit. Compare the historical fit inputs and printed A-8
  separately. The unweighted mean absolute relative deviations against PPB
  describe agreement with evaluated tables from the same source. There is no
  independent physical acceptance threshold. The retained γ± and three mass
  densities from benchmarks/2026-nacl-solubility check implementation agreement.
  The density conversion uses the benchmark NaCl formula mass and one kg water.
- `figure-2.csv` compares each binary from held-2014-strategy2/2 with the
  [Held et al.](https://doi.org/10.1016/j.cherd.2014.05.017) Fig. 2 **lines** in
  fits/2014-held. Both screening and packing use 0.88σ. Screening is inferred
  from the curves. Keep the packet water diameter with the negative final
  exponent from Held 2008 Eq. 7. Override only the Table 2 footnote a/b
  interaction and the water dielectric at each of the two temperatures.
  The retained dielectric values come from [Ascani and Held **2021**, Table 5](https://doi.org/10.1002/zaac.202100032),
  correcting the year in the historical run metadata. Compare the separate
  KCl results at 1 mol/kg with [Archer Table 7](https://www.nist.gov/system/files/documents/srd/jpcrd554.pdf#page=9).
  The line tolerance applies only to Fig. 2.
- `summary.json` reports maximum absolute Φ differences, counts of points
  exceeding 0.005, and separate same-Engine checks at relative tolerance
  10⁻¹⁰. The script returns a failure status after saving both comparisons
  if any check misses. Keep all points, including the NaCl marker overlap
  near 1.4 mol/kg at 298.15 K. The plotted symbol obscures the model line
  there. The separate C3-sigma-1 pytest comparison uses strategy2/1 with σ
  screening and an absolute 10⁻⁵ limit on ln γ± and Φ at 298.15 K.

The NaCl refit interval is 273.15–373.15 K. Inherited chloride citations
retain their 298.15 K warning. At the upper molality endpoint native conversion
can report ionic strength one floating-point step above 6 mol/kg. Keep the
warnings and original feed. The two Fig. 2 states do not extend the packet
domain or establish a continuous dielectric law. Mixed-solvent transfer lacks
the original 308.15 K butanol dielectric and clearance.
