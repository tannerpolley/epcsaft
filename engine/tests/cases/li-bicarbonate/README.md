# Lithium carbonate bicarbonation and thermal precipitation

A declared liquid, water–CO₂ vapor and crystalline Li₂CO₃ coexist in native ePC-SAFT. The liquid contains water, Li⁺, dissolved CO₂, HCO₃⁻, CO₃²⁻, H₃O⁺ and OH⁻. NaCl and KCl inventories are optional. The three aqueous reactions are in reactions.json. The fitted prototype gives 71.75 g Li₂CO₃ equivalent/L of liquid at 20 °C and 5 bar total, and 21.03 g/L at 90 °C and 1 bar total. The hot vapor has a CO₂ mole fraction of 0.311. An air stripper has a different CO₂ chemical potential. Product purity, stripping kinetics and impurity precipitation require additional evidence.

## Parameters and reference states

The base is Lithium_Extraction at 97445c1840066f1418cb811181ffd17ecb33eef1, aqueous chlorides Option 1 primary/2, with its water association, Born and ion-fraction suppression model. Water permittivity is held at the source value of 78.09. The chloride fit's qualified temperature is 298.15 K. The formal-carbonate terms come from its analyses/shared/li2co3_solubility.py and analyses/prototypes/li2co3_solubility/results/joint_temperature_wang_zhou_fit.json. The Li/CO₃ and Na/CO₃ dispersion interactions are −2.1575603737033995 and −2.505547725189696. The solid law is ln K = −8.405220544566362 + 503.0941627432669 K/T on the infinite-dilution molality basis at 101325 Pa, with the crystallographic molar-volume pressure correction. Carbonate has m = 1, σ = 2.4422 Å, ε/k = 249.26 K and a 2.4422 Å Born diameter. The source solid law spans 283.15–363.15 K.

The Engine's frozen Amine-Thermodynamics A7 packet supplies four additional species, their ion diameters, and the available cross interactions. The A7 hydronium record replaces the chloride-only hydronium. The water and carbonate records retain the Wang calibration. The full packet specifies all pair coefficients, source locators, charges and correlation domains. Values transferred between solvent models are exploratory.

| A7 species | m | σ (Å) | ε/k (K) | Born / DH diameter (Å) | water kᵢⱼ at 313.15 K |
|---|---:|---:|---:|---|---:|
| CO₂ | 2.0729 | 2.7852 | 169.21 | — | −0.0464169011 |
| HCO₃⁻ | 1 | 2.9296 | 70 | 3.00 / 2.9296 | 0.7650000234 |
| H₃O⁺ | 1 | 3.4654 | 500 | 1.218 / 3.4654 | 0.25 |
| OH⁻ | 1 | 2.0177 | 650 | 3.081076894 / 2.0177 | −0.25 |

CO₂/water also carries the A7 slope −35.6650522 K against (1/T − 1/313.15 K). Its two cross association edges have εᴬᴮ/k = 878.324898 K and κᴬᴮ = 0.037619728. The chloride water self edge is 2425.7 K and 0.04509. A7 uses density-dependent solvent permittivity. The neutral CO₂ permittivity 1.4122 comes from Engine MEA nine-species estimation packet v1 for use with the chloride mixing rule. Missing consumed unlike interactions use explicit geometric-mean dispersion (kᵢⱼ = 0). Each such pair is labeled prototype-zero.

The selected R1/R2/R3 correlations and source bases come from MEA-Absorption-Column at d01f5d11a3dbdaefe9ca09be54005c1c4f025602, MEA_F2_ae17803e/engine-reactions.json. R1 and R3 use the raw mole-fraction infinite-dilution basis. R2 uses the A7 common-molality basis. Its lower temperature limit is 293.15 K. The chloride and acid–base packets supply no Li/HCO₃ interaction. Only that coefficient was estimated.

## Measurement and fit

Hounjet, Mobarok and Bhatt measured triplicate dissolution under pure CO₂. Each row of hounjet.csv transcribes Table S1 on page 3, identified by its reported temperature, CO₂ pressure and replicate columns. The reported concentration is g LiHCO₃ equivalents per kg gravimetric mass loss. Table S1 calculates that denominator as filtrate mass minus dry carbonate residue. The native regression therefore compares mol Li per kg of **total filtrate**, obtained from liquid Li mole fraction times molar density divided by mass density. Scores below convert predictions back to the reported gravimetric basis. The model represents the reported CO₂ pressure as a pure CO₂ reservoir, setting liquid pressure equal to that pressure and neglecting the small water vapor pressure contribution at 295 K. [Original data, Tables S1–S2](https://ars.els-cdn.com/content/image/1-s2.0-S1383586625024426-mmc1.docx) · [Article](https://doi.org/10.1016/j.seppur.2025.133845)

| 295 K series | Table S1 mean | Zero adjustment | One fitted kᵢⱼ | Baseline AARD | Fitted AARD |
|---|---:|---:|---:|---:|---:|
| 395 kPa, training | 122.63 | 129.03 | 122.56 | 5.332% | 2.875% |
| 821 kPa, holdout | 134.54 | 148.70 | 140.40 | 10.546% | 4.369% |
| Six replicates pooled | | | | 7.939% | 3.622% |

The fitted kᵢⱼ is 0.2872903 with local standard error 0.1362807 from the triplicates at 395 kPa (one pressure, two residual degrees of freedom). The fit uses log mol Li/kg solution, with the triplicate standard deviation on that scale. The uncertainty covers within-condition repeatability. Between-temperature transfer, systematic pressure errors and the hot residual remain unvalidated. A single training temperature gives no independent temperature slope. The 275 K measurements are outside both retained reference intervals. Zero applied CO₂ is a separate experimental condition.

The unadjusted/fitted cold predictions at 20 °C and 1 bar total are 53.04/50.91 g LCE/L, rising to 75.82/71.75 at 5 bar. At 25 °C and 5 bar they are 71.93/68.28. At 90 °C and 1 bar they are 21.33/21.03. The fitted dry reservoir at 90 °C and 0.1 bar CO₂ gives 16.29 g/L. These calculations do not establish a 7–10 g/L equilibrium hot residual. Each liter refers to the Engine liquid volume. A 25 °C, 5 bar run with 0.1 mol each NaCl and KCl per kg initial water gives 67.52 g/L fitted.

At 25 °C and 1040 kPa, patent Example 5 reports 78 g LCE/L in a liquor carbonated as described in Example 3. The baseline/fitted wet-stage predictions using 1040 kPa total are 83.01/78.33. Example 5 reports 3390 ppm Li remaining after two hours at atmospheric pressure and 85 °C. Example 6 adds air stripping. These endpoints lack controlled hot CO₂ partial pressures. The nominal downstream 60 → 10.33 g/L swing is a process scenario. Haehnel describes pressure-dependent solubility, but row-level data from that paper were unavailable for this fit. Linneen's chloride purification experiments provide a different process basis. [Patent examples](https://patents.google.com/patent/EP1037854B1/en) · [Haehnel](https://doi.org/10.1002/prac.19371481102) · [Linneen et al.](https://doi.org/10.1016/j.seppur.2018.05.020)

## Verification and use

All 29 Wang rows in wang.csv reproduce the retained pure-water and NaCl formal-carbonate predictions within 3 × 10⁻¹² g LCE/kg water. The closed-carbonate AARD is 3.189051%. Each row retains its table and row locator. The Wang rows constrain the original solid model. [Wang et al.](https://doi.org/10.1016/j.jct.2018.03.027)

The native compiled Jacobian passed 5,040 entrywise finite-difference comparisons at 14 wet-stage points. Maximum absolute classified residual was below 2 × 10⁻¹³. Two epcsaft-pse blocks with IPOPT pass the entire cold liquid into the 90 °C stage, removing the cold solid and gas. Both cases reached optimal termination, precipitating 0.78774 mol at zero adjustment and 0.73174 mol with the fitted interaction. The corresponding finite feeds contain 2 mol carbonate and 3 mol added CO₂ per kg initial water. The fitted reservoir sweep returned all 16 states at 20, 25, 85 and 90 °C from 0.1 to 10 bar. All eight 15 and 95 °C endpoint requests retain their source-interval refusal. No experimental coverage of the full requested temperature–pressure rectangle was established.

The dev wheel exposes the declarations under epcsaft.examples.li_bicarbonate.model. Import case, call it with temperature in kelvin and total pressure in pascals, then pass the returned model and problem to epcsaft.equilibrium.solve_equilibrium. The default interaction is zero. Pass interaction=0.2872902673678629 for the cold fitted candidate. For a declared pure CO₂ reservoir, pass dry_gas=True. Inventory and positive phase amounts matter when interpreting a saturation concentration.

In the source checkout run study.py to regenerate results.json, verify.py for verification.json and test_bicarbonate.py with pytest. Run stages.py with epcsaft-pse available. The connected-block check used epcsaft-pse at 859b09e. The native admission change permits log-linear combinations of the already supported fluid observables beside a solid. Each constituent observation passes the usual individual admissibility checks.
