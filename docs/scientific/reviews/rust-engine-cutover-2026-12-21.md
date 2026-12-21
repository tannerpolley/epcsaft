# Rust Engine cutover evidence, 21 December 2026

The Wave I candidate reduced the sum of six solve medians by **5.89%** with
zero timing-gate failures and a maximum solve-state difference of **7.515 × 10⁻¹⁴**.
The [final review](https://github.com/tannerpolley/epcsaft/issues/622#issuecomment-7901924052)
accepted the Stage 4C gates. This record freezes the comparison before deletion
for [Stage 4D](https://github.com/tannerpolley/epcsaft/issues/622) under
[#610](https://github.com/tannerpolley/epcsaft/issues/610). It makes no claim
about an installed post-cutover package. Rollback uses the prior qualified release.

## Frozen source and images

The annotated tag `engine-cpp-final` (object
`0d68619278fb98c19926abdd78e312f90853bbf8`) peeled locally and on origin to
`0c707ccb13c3b8fee9b5277e6d104c4872b834d1`, tree
`01b2f858368e152900406125f9978c08fe5a8edf`. Its name falls outside the
`v[0-9]*` release qualification trigger. Both arms used this revision.

| Input or loaded image | SHA-256 |
| --- | --- |
| engine/rust/Cargo.lock | 9673da9202177d3179e5a46945feefcff51387636ab96819a1926d5961e09a6a |
| uv.lock | 5c5cee0b193c21e4e7a34d7f868536b55877be2714b23644c125c774aac95920 |
| C++ core | 20d9fa2ca5d012c5b123ce53fe95d74a13942f79a2b0f62c9d5e9d80b9e61bd7 |
| C++ native library | 3797d8d8f19812c4c5203aeab8249dc5aed0a8de97b29f113bb8c747d9a3325a |
| C++ ASL | a2d9e311ed2fb774babad2b657f92fe837ac5bc050f72d93968880869c5bb81a |
| Rust core and native library | 2027ec5b12878b65fceac92334b8f2e0f486c77694c9c169508f5aa4e6fd95a8 |
| Rust ASL | 75e33c7f023bb0ba61b520d6834af9ee3be4888a92f925ddd460181caf38cc18 |

The editable incumbent used Meson release, GCC 13.3.0, C++17, -O3, no LTO
and MA57. The cp313 candidate used rustc 1.96.1, LLVM 22.1.2, the release
profile, maturin 1.16.0, PyO3 0.30.1 and pounce-rs. The manifest and loaded
images identify separate build and execution checks.

## Qualification scope and exceptions

[Run 50318097579](https://github.com/tannerpolley/epcsaft/actions/runs/50318097579)
used `17b5282738c2374c31fdac106463edd5003aa5a8`. All 27 candidates passed
staging and native audit. All 27 CI replay steps were skipped, leaving their
results `unverified` and the aggregate report failed. The
[D2/D3 decision](https://github.com/tannerpolley/epcsaft/issues/622#issuecomment-7848890798)
credits one local full replay on manylinux_2_28_x86_64 cp313 and waives 26
other targets. The local wheel and CI wheel have distinct hashes. Neither is
the later Wave I wheel. The inventory retains each CI manifest, result,
archive digest and member digests, plus the local build result.

The [Wave I comparison](https://github.com/tannerpolley/epcsaft/issues/622#issuecomment-7895600509)
reported 34,311 oracle rows across Stages 1–4. Of these, 34,019 passed
strictly, 109 passed with bounded rounding, 165 matched refusals and 18
remained outside the strict limit. The inventory retains the original 18
failed rows from the qualification revision. Wave I reported the same set.

| D2 exception | Rows | Basis for acceptance |
| --- | ---: | --- |
| fit.actions.salt | 2 | Order-one cancellation with condition number 3.01 × 10⁶ and 6.48 digits lost. Relative errors against 113-bit binary128 were 1.52 × 10⁻⁹ for C++ and 1.24 × 10⁻⁹ for Rust. |
| fit.pareto.law | 16 | Both arms met 10⁻⁷. A counterfactual isolated L-BFGS reset ordering in pounce-algorithm 0.20.0. |

D3 also accepted refreshing three local-field constants (5.4 × 10⁻¹⁵ relative),
cumulative seeded work counts, message changes, root_density_side values
−1/+1, stability-trial diagnostic keys and removal of a spurious parent branch
label. Downstream work through failure remains undecided in the tables.

## Reading and reproducing the record

The [evidence inventory](rust-engine-cutover-2026-12-21-evidence.json)
has SHA-256 `c3b55422e9e2be0be32776a23dc665da8e94ca093228ad815de5a3dd5f62817f`.
Its source digests are relative to the original build/perf-wavei-bench
directory. It retains timing summaries with per-fit observation arrays reduced
to counts, all AB/BA pair tables, initial scores, repeat medians, work,
corpus inventories and validation categories. The reproduction section gives
the original commands and suite order. Use a separate prepared checkout with
the benchmark helpers, downstream environments and private inputs. The
inventory alone cannot regenerate private replays. Binaries, raw logs and
private inputs remain outside this record.

## Wave I results, 20 December 2026

By Wave H timing rules, Rust recorded 24 lower times, two higher times and three undecided workloads out of 29. Using EIV internal calculation times gives 26 lower, zero higher and three undecided. Mixed and salt each changed direction once in five pairs. Their lower medians fall within observed variation, so neither establishes a measurable advantage. Treating those two as unresolved gives 22/2/5 end to end and 24/0/5 for matched compute. Single observations describe this run only. No matched median trailed C++, so no profile was run.

Six solve medians summed to 36.7358555 ms for C++ and 34.570297 ms for Rust (−5.894945%). Summing times within each order and averaging the AB and BA changes per pair gave a median −6.249409% and range −6.273860% to −5.092502%. All three gates had zero failures. Maximum solve state difference was 7.515 × 10⁻¹⁴. Gross required 211 more iterations and 231 more evaluations in Rust. Neutral used 2,034 fewer iterations and 2,066 fewer Hessian calls.

## Build and timing basis

Main 0c707ccb13c3b8fee9b5277e6d104c4872b834d1 produced epcsaft-0.2.2-cp313-cp313-manylinux_2_28_x86_64.whl with thin LTO, stripped symbols and 12 Cargo jobs. The wheel contained 30,322,545 bytes and all 128 RECORD hashes verified. SHA-256 was 6e2b0ebed7cb2050596f64cd107f981e9e161c5db8faa4c6055632116e708b4e. Both environments loaded core and ASL under CPython 3.13.14. Seven fresh isolated core imports per arm gave C++ 84.393 ms (80.799–89.529) and Rust 44.242 ms (42.272–45.702). The second cache check confirmed a hit. The build target was removed on exit.

Δ means 100 × (Rust/C++ − 1). The timing column follows Wave H and describes direction only. OpenBLAS, OpenMP and MKL each used one thread. Bytecode caching remained enabled. Suites ran serially with native worker counts as reported. Mixed used two workers. The one-pair C++ control preceded the one-pair controlled fit and five AB/BA solve pairs, without a change override. F1 and Cp use the separate evaluations from the five-pair run. The full fit used 32 versus 24 workers under the respective defaults, so its wall time compares shipped configurations. The other workloads used one observation per arm except the four alternating series below. Cameretti qualified for repeats at −3.6743% and all repeats retained 1,800 successes per arm.

## Agreement and interpretation

The nine corpus inventories matched. Timing alone cannot establish numerical equivalence. Mixed returned successfully on both arms with 27,674,753 classified matches, 74 scaled misses, 20 other numerical differences and two unknowns. Salt had 50 message differences and one pressure-error miss (−2.973 versus +8.136 µPa). Incipient had nine message differences. The validation tables use the initial pair’s classifier and retain all discrepancies. The original validation directory held the detailed comparisons and alignment records.

Rust dilution failed while hashing the missing libepcsaft_native.so. Both TPD scripts asserted that stability was unavailable when the prediction supplied it. In all five Rust Tutorial 02 runs the parameter Jacobian finite-difference check failed as in Wave H. The second convergence order was 1.58693094 versus 2.09389639 for C++, outside the required open interval (1.7, 2.3). These three timings include work through failure and remain undecided.

Rust alone runs verify-installed-wheel.py before the EIV calculation clock. Three independent verifier runs took 0.74, 0.75 and 0.75 s, exceeding the affine and short end-to-end penalties. No time was subtracted. Internal EIV counts matched in each mode. The full comparison retains both timing bases and final costs.


## Key solves and F1

Work shows iterations, evaluations and Hessian calls. Serial rows show reference computations, columns, density solves and equilibrium iterations. Fit shows workers, iterations, residual and Jacobian evaluations.

| Workload | C++ ms | Rust ms | Δ % | Timing | Work | Agreement | A=A Δ % |
| --- | --- | --- | --- | --- | --- | --- | --- |
| case-6/figure-2-point-7/cold | 2.088 | 1.902 | -8.92 | beat | 3/11/4 → 3/11/3 | 4.52e-15 | -4.012 |
| case-6/figure-2-point-7/accepted | 2.259 | 2.089 | -7.50 | beat | 7/11/8 → 7/11/8 | 9.35e-15 | -0.428 |
| case-7/flash-5918.5286-Pa/cold | 6.949 | 6.763 | -2.67 | beat | 19/35/20 → 19/35/20 | 4.98e-14 | -1.985 |
| case-7/flash-5918.5286-Pa/accepted | 5.379 | 4.920 | -8.53 | beat | 17/22/18 → 17/22/18 | 7.51e-14 | -2.841 |
| khudaida/sequential-8 | 15.646 | 15.017 | -4.03 | beat | 40/69/48 → 40/69/47 | 1.56e-14 | -0.811 |
| mea-nominally-unloaded/353.15-K | 4.415 | 3.880 | -12.12 | beat | 13/19/14 → 13/19/14 | 5.09e-16 | +2.474 |
| Sum | 36.735855 | 34.570297 | -5.89 | beat | six medians | — | -1.129 |
| mea-f1/residual-jacobian | 1564.983 | 966.693 | -38.23 | beat | 295/4300/947/1342 → 215/2801/813/1342 | 1.41e-11 | -0.164 |
| fit | 2463.115 | 1758.804 | -28.59 | beat | 32/14/15/12 → 24/14/15/12 | 6.79e-12 | -0.682 |
| mea-cp/hilliard-353.15-K-0.358 | 68.461 | 35.058 | -48.79 | beat | 3/300/10/13 → 1/131/6/13 | 1.33e-11 | -0.173 |

## Equilibrium corpora

Work shows retained inventory and available iterations, evaluations and Hessian calls. None denotes an unreported count. All nine inventories matched.

| Workload | C++ ms | Rust ms | Δ % | Timing | Work | Agreement | A=A Δ % |
| --- | --- | --- | --- | --- | --- | --- | --- |
| cameretti | 1290.630 | 1183.576 | -8.29 | beat | 1800 | True |  |
| gross | 582.582 | 419.578 | -27.98 | beat | 721/724 · 3605/5078 → 3816/5309 | True |  |
| neutral | 4791.668 | 3200.874 | -33.20 | beat | 63/70 · 12303/63077/14735 → 10269/54290/12669 | True |  |
| replay-declared | 1361.373 | 1169.272 | -14.11 | beat | 1847 rows, 263 cases · 70/116/70 → 71/119/70 | True |  |
| replay-continuation | 331.125 | 155.083 | -53.16 | beat | 845 rows, 86 cases | True |  |
| replay-fitting | 637.108 | 340.092 | -46.62 | beat | 189 rows, 3 cases | True |  |
| replay-asl | 1685.853 | 1354.887 | -19.63 | beat | 1479 rows, 31 cases | True |  |
| mea-family | 3247.215 | 2959.748 | -8.85 | beat | 73 · 3201/7686/3270 → 3195/8542/3275 | True |  |
| matrix | 1397.012 | 1222.836 | -12.47 | beat | 42 · 454/731/472 → 458/724/472 | True |  |

## Validation

Counts show scaled matches, differences and unknowns from the retained classifier. Exit codes are C++ followed by Rust. Differences include messages and unaligned histories.

| Workload | C++ ms | Rust ms | Δ % | Timing | Work | Agreement | A=A Δ % |
| --- | --- | --- | --- | --- | --- | --- | --- |
| mixed | 18753.634 | 18702.550 | -0.27 | beat | [27674753, 94, 2] | [0, 0] |  |
| dilution | 473.632 | 347.442 | -26.64 | undecided | [65567, 34434, 2] | [0, 1] |  |
| tpd | 450.638 | 230.643 | -48.82 | undecided | [2791, 389, 2787] | [1, 1] |  |
| incipient | 279.409 | 168.069 | -39.85 | beat | [449, 9, 0] | [0, 0] |  |
| salt | 244.230 | 240.635 | -1.47 | beat | [3341, 51, 0] | [0, 0] |  |
| polar | 320.955 | 279.695 | -12.86 | beat | [3247, 0, 0] | [0, 0] |  |
| eiv-initial | 1734.840 | 1032.063 | -40.51 | beat | [2304, 114, 0] | [0, 0] |  |
| eiv-affine | 254.496 | 871.833 | +242.57 | trail | [142, 11, 0] | [0, 0] |  |
| eiv-short | 769.081 | 1136.824 | +47.82 | trail | [77, 130, 0] | [0, 0] |  |

## Tutorials

| Workload | C++ ms | Rust ms | Δ % | Timing | Work | Agreement | A=A Δ % |
| --- | --- | --- | --- | --- | --- | --- | --- |
| t1 | 6440.000 | 6060.000 | -5.90 | beat | 17/17 both | [True, True] |  |
| t2 | 3180.000 | 3000.000 | -5.66 | undecided | 18/18 → 17/18 | [True, False] |  |

## EIV internal calculation

| Mode | States | Targets | C++ ms | Rust ms | Δ % | Iterations/residual/Jacobian | C++ cost | Rust cost |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| initial | 84 | 160 | 1567.8843 | 119.7238 | -92.36 | [0, 0, 1] | 40.201532608680395 | 40.201532608689185 |
| affine | 6 | 9 | 113.6498 | 21.6928 | -80.91 | [0, 0, 1] | 0.7812692995581165 | 0.7812692995565421 |
| short | 6 | 9 | 390.0724 | 131.9351 | -66.18 | [3, 3, 4] | 0.05467031910452537 | 0.054670319106339654 |

## Full F1 CPU and work

| Arm | Wall s | Critical CPU s | Worker CPU s | Process CPU s | Workers | Iterations | Residual | Jacobian | Final cost |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| aa A | 2.6533220740020624 | 2.369970744 | 42.892326123000004 | 43.389734434 | 32 | 14 | 15 | 12 | 31.123726998621887 |
| aa B | 2.6352349980006693 | 2.320227155 | 42.572466662000004 | 43.078492057000005 | 32 | 14 | 15 | 12 | 31.123726998621887 |
| vs-wavei-fit A | 2.463115304999519 | 2.1772923410000002 | 40.453211164 | 40.92527716 | 32 | 14 | 15 | 12 | 31.123726998621887 |
| vs-wavei-fit B | 1.7588043120049406 | 1.620232861 | 34.475767477 | 34.75819406 | 24 | 14 | 15 | 12 | 31.12372699862274 |

## Paired timing checks

| Run | Gate failures | Six C++ ms | Six B ms | Δ % | Max solve difference | Serial F1 CPU A/B ms | Cp CPU A/B ms |
| --- | --- | --- | --- | --- | --- | --- | --- |
| aa | 0 | 38.95426 | 38.5145 | -1.13 | 0 | 1558.965 / 1556.370 | 68.354 / 68.308 |
| vs-wavei-fit | 0 | 37.18656 | 35.27946 | -5.13 | 7.51e-14 | 1554.913 / 974.110 | 67.902 / 35.143 |
| vs-wavei-p5 | 0 | 36.73586 | 34.5703 | -5.89 | 7.51e-14 | 1562.988 / 966.061 | 68.431 / 35.046 |

## Five-pair key solves

| Solve | Pairs | C++ ms | Rust ms | Δ % | Paired range % | Spread includes zero | Max state difference |
| --- | --- | --- | --- | --- | --- | --- | --- |
| case-6/figure-2-point-7/cold | p5 | 2.08796 | 1.90162 | -8.92 | [-11.71, -8.24] | False | 4.52e-15 |
| case-6/figure-2-point-7/accepted | p5 | 2.25854 | 2.08916 | -7.5 | [-9.46, -5.88] | False | 9.35e-15 |
| case-7/flash-5918.5286-Pa/cold | p5 | 6.94896 | 6.76315 | -2.67 | [-3.78, -2.03] | False | 4.98e-14 |
| case-7/flash-5918.5286-Pa/accepted | p5 | 5.37907 | 4.92023 | -8.53 | [-8.66, -8.0] | False | 7.51e-14 |
| khudaida/sequential-8 | p5 | 15.64646 | 15.01651 | -4.03 | [-4.58, -2.72] | False | 1.56e-14 |
| mea-nominally-unloaded/353.15-K | p5 | 4.41486 | 3.87962 | -12.12 | [-12.24, -11.3] | False | 5.09e-16 |

## Alternating pairs

All times in seconds. Pair one is the original observation. The starting arm reverses each pair.

| Workload | Pair | C++ | Rust | Δ % |
| --- | --- | --- | --- | --- |
| cameretti | 1 | 1.268258 | 1.221659 | -3.6743 |
| cameretti | 2 | 1.304803 | 1.158146 | -11.2398 |
| cameretti | 3 | 1.217908 | 1.197099 | -1.7085 |
| cameretti | 4 | 1.292453 | 1.183576 | -8.4241 |
| cameretti | 5 | 1.290630 | 1.096595 | -15.0342 |
| cameretti | Median | 1.290630 | 1.183576 | -8.2947 |
| cameretti | Range | 1.217908–1.304803 | 1.096595–1.221659 | -15.034162–-1.708530 |
| mixed | 1 | 18.753634 | 18.702550 | -0.2724 |
| mixed | 2 | 18.722596 | 18.508935 | -1.1412 |
| mixed | 3 | 18.720854 | 18.557216 | -0.8741 |
| mixed | 4 | 18.755473 | 18.725066 | -0.1621 |
| mixed | 5 | 18.763245 | 18.791582 | +0.1510 |
| mixed | Median | 18.753634 | 18.702550 | -0.2724 |
| mixed | Range | 18.720854–18.763245 | 18.508935–18.791582 | -1.141197–0.151024 |
| salt | 1 | 0.249192 | 0.240635 | -3.4339 |
| salt | 2 | 0.244230 | 0.239385 | -1.9837 |
| salt | 3 | 0.248137 | 0.241078 | -2.8447 |
| salt | 4 | 0.241510 | 0.242692 | +0.4892 |
| salt | 5 | 0.242031 | 0.239820 | -0.9135 |
| salt | Median | 0.244230 | 0.240635 | -1.4719 |
| salt | Range | 0.241510–0.249192 | 0.239385–0.242692 | -3.433931–0.489157 |
| t2 | 1 | 3.170000 | 3.160000 | -0.3155 |
| t2 | 2 | 3.190000 | 2.980000 | -6.5831 |
| t2 | 3 | 3.180000 | 3.000000 | -5.6604 |
| t2 | 4 | 3.220000 | 3.000000 | -6.8323 |
| t2 | 5 | 3.180000 | 3.050000 | -4.0881 |
| t2 | Median | 3.180000 | 3.000000 | -5.6604 |
| t2 | Range | 3.170000–3.220000 | 2.980000–3.160000 | -6.832298–-0.315457 |

## Wave H to Wave I

Three pairs in H and five in I. Changes compare separate runs. The C++ core and native library hashes match across waves.

| Workload | H C++ s | H Rust s | I C++ s | I Rust s | Rust change ms | Rust change % | H gap % | I gap % | Gap change pp |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| mixed | 18.761955 | 19.012707 | 18.753634 | 18.702550 | -310.156584 | -1.631312 | +1.336490 | -0.272393 | -1.608883 |
| t2 | 3.130000 | 3.300000 | 3.180000 | 3.000000 | -300.000000 | -9.090909 | +5.431310 | -5.660377 | -11.091687 |

## Host load

The 32-CPU host ran suites serially. Loads are 1, 5 and 15 minute averages.

| Block | Local time | Load averages |
| --- | --- | --- |
| Build | 14:59:26 | 1.43, 1.88, 7.31 |
| Preparation | 15:06:15 | 2.26, 2.68, 5.83 |
| Imports | 15:06:26 | 2.21, 2.65, 5.79 |
| A=A | 15:06:27 | 2.21, 2.65, 5.79 |
| Controlled fit | 15:06:47 | 4.15, 3.05, 5.85 |
| Five pairs | 15:07:04 | 5.76, 3.47, 5.93 |
| Corpora | 15:07:11 | 5.46, 3.45, 5.91 |
| Validation | 15:07:41 | 5.60, 3.75, 5.93 |
| Tutorials | 15:08:58 | 2.70, 3.26, 5.59 |
| Repeats | 15:09:17 | 2.22, 3.11, 5.49 |
| Wheel verification | 15:12:14 | 1.52, 2.41, 4.79 |
| Extra repeats | 15:12:23 | 1.39, 2.37, 4.77 |

## Solve observations by order

Each entry gives C++ / Rust in milliseconds.

| Solve | Pair | AB | BA |
| --- | --- | --- | --- |
| case-6/figure-2-point-7/cold | 1 | 2.319567 / 2.020669 | 2.087248 / 1.867170 |
| case-6/figure-2-point-7/cold | 2 | 2.057329 / 1.878210 | 2.085638 / 1.905089 |
| case-6/figure-2-point-7/cold | 3 | 2.106948 / 1.936999 | 2.085529 / 1.858420 |
| case-6/figure-2-point-7/cold | 4 | 2.081348 / 1.898159 | 2.110988 / 1.948900 |
| case-6/figure-2-point-7/cold | 5 | 2.100049 / 1.918429 | 2.088668 / 1.860720 |
| case-6/figure-2-point-7/accepted | 1 | 2.257998 / 2.144678 | 2.259078 / 2.050419 |
| case-6/figure-2-point-7/accepted | 2 | 2.224147 / 2.095209 | 2.250868 / 2.116858 |
| case-6/figure-2-point-7/accepted | 3 | 2.261477 / 2.113779 | 2.297767 / 2.062978 |
| case-6/figure-2-point-7/accepted | 4 | 2.321897 / 2.083108 | 2.278858 / 2.082278 |
| case-6/figure-2-point-7/accepted | 5 | 2.252408 / 2.096198 | 2.244588 / 2.050619 |
| case-7/flash-5918.5286-Pa/cold | 1 | 7.108710 / 6.887482 | 6.919251 / 6.639383 |
| case-7/flash-5918.5286-Pa/cold | 2 | 6.935982 / 6.783052 | 6.933901 / 6.804812 |
| case-7/flash-5918.5286-Pa/cold | 3 | 7.009931 / 6.869562 | 6.982772 / 6.679403 |
| case-7/flash-5918.5286-Pa/cold | 4 | 6.904301 / 6.707243 | 7.015181 / 6.853012 |
| case-7/flash-5918.5286-Pa/cold | 5 | 6.961941 / 6.743252 | 6.928641 / 6.622893 |
| case-7/flash-5918.5286-Pa/accepted | 1 | 5.385950 / 4.963323 | 5.372200 / 4.865613 |
| case-7/flash-5918.5286-Pa/accepted | 2 | 5.399560 / 5.003263 | 5.421599 / 4.913363 |
| case-7/flash-5918.5286-Pa/accepted | 3 | 5.340910 / 4.975302 | 5.402480 / 4.907713 |
| case-7/flash-5918.5286-Pa/accepted | 4 | 5.446919 / 5.002373 | 5.361970 / 4.870583 |
| case-7/flash-5918.5286-Pa/accepted | 5 | 5.351940 / 4.927103 | 5.356090 / 4.886773 |
| khudaida/sequential-8 | 1 | 15.588153 / 15.053898 | 15.753162 / 14.934937 |
| khudaida/sequential-8 | 2 | 15.632993 / 15.316425 | 15.659932 / 15.125586 |
| khudaida/sequential-8 | 3 | 15.629142 / 15.045266 | 15.702342 / 14.852767 |
| khudaida/sequential-8 | 4 | 15.574595 / 14.895858 | 15.708182 / 15.051007 |
| khudaida/sequential-8 | 5 | 15.712022 / 14.987756 | 15.626072 / 14.916028 |
| mea-nominally-unloaded/353.15-K | 1 | 4.449346 / 4.000048 | 4.368676 / 3.822348 |
| mea-nominally-unloaded/353.15-K | 2 | 4.369726 / 3.886659 | 4.543814 / 3.941618 |
| mea-nominally-unloaded/353.15-K | 3 | 4.445885 / 3.968188 | 4.478805 / 3.863298 |
| mea-nominally-unloaded/353.15-K | 4 | 4.340145 / 3.847508 | 4.436046 / 3.872578 |
| mea-nominally-unloaded/353.15-K | 5 | 4.393675 / 3.927858 | 4.357715 / 3.833438 |
