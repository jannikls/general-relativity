# Gyroscopic tidal exchange at a black-hole horizon for arbitrary multipoles

Jannik Schilling · 30 December 2026 · four-dimensional vacuum general relativity

**Result.** The previously fitted factor follows analytically for every allowed EEB and BBB multipole triple. The same coefficient governs the balanced, first-frequency Schwarzschild horizon current. The odd-magnetic cubic contributions to heating and axial torque vanish. A lower-order rotation constraint can still require spin evolution or support. The stationary assertion is a projection on the specified branch. This establishes a workless exchange under the fixed-charge assumptions. A global retarded Love response still requires matching.

[Full channel and flux tables](RESULTS.md) · [Read the derivation](DERIVATION.md) · [Spin and pole calculation](SPIN.md) · [Dynamic Schwarzschild test](DYNAMIC.md) · [Exact limitations](SCOPE.md)

Zhang's [Supplement S7 and S10–S12](https://zenodo.org/records/25248655) already treats exchange, the Einstein current and electric running. The question here is the finite three-leg coefficient. The conjecture and targets preceded the derivation. The stationary calculation extends an earlier solver. See [the literature comparison](PRIORITY.md) for attribution and literature coverage.

## Law

Take \(E=+\partial\partial\phi\) and higher derivatives, \(\nabla\times A=2\nabla b\), and fix the additional mixed horizon spin \(J_H^a\) to zero in the specified frame. Use ordered, labelled slots, right-handed epsilon and one STF cross-contraction \(T\). For EEB the magnetic slot is third. Let
\[
 L_\ell=(\ell-1)\ell(\ell+1)(\ell+2),\quad
 p_\ell={\ell!\over(2\ell-1)!!\,\ell(\ell-1)},\quad
 k_{ij}={\ell_i+\ell_j-\ell_k-1\over2}.
\]
For nonnegative integral \(k_{ij}\), \(N=\ell_1+\ell_2+\ell_3\) and \(M=1\),
\[
 \tau={2p_1p_2p_3\over3\,N!!\,k_{12}!k_{13}!k_{23}!}
 \begin{cases}L_1+L_2-L_3 & EEB,\\ L_1+L_2+L_3 & BBB.\end{cases}
\]
The contraction vanishes outside that domain. In cyclic order \(F_{jk}=-12\tau T m_i\) for code spin \(J_z=-i\). For three slowly varying Schwarzschild tides the time-integrated kernel is \(F_{jk}=-48\tau T\nu_i\) with \(\nu_i=-i\omega_i\) and \(\sum\nu_i=0\). The proof removes the common part of the readings and gives a skew map on the balanced plane. A full three-by-three representative is not unique.

## Evidence at a glance

| Test | Result |
|---|---|
| Stationary 4D projected exterior series vs weak horizon flow and closed law | 117/117 components (83 nonzero) in 39 rows and 15 channels through rank eight |
| First 32 rows vs earlier examples | 96/96 components, including all 54 original components |
| Nonzero original rows without an eligible mixed spin dipole | 9 rows covering 5 channels |
| Independent unspun ingoing metric solve | 36/36 components, 2 rate triples, repeated with changed pair data |
| Angular sweep through rank eight | 107/107 distinct allowed channels, one nonzero STF contraction each |
| Lean 4.37.1 formal results | 32 parameterized lemmas, one constant identity and 15 channel evaluations. All 48 supplied mutations fail with the original proofs. Only standard axioms occur |
| Additional unspun metric fault injections | 18/18 detected |

At the alternative \(q=-1024/105\), \(\delta J_a=-(32/105)M^7E^{bc}B_{abc}\). The exterior pole is \(48/5\), the slope \(16/9\), and the first \(F_{12}\) is \(-4096/175\). The [dipole-free rows](SPIN.md) fix the original five values independently of that choice.

The [complete angular table](results/flow.txt), [stationary 4D terms](results/bulk.txt), [changed-grid interval pass](results/refine.txt), [unspun currents](metric/dynamic.dat), [Lean source](lean/Gyro.lean) and [Lean receipt](results/lean.json) are machine readable. [Numerical methods](NUMERICS.md) defines the columns and interval boundaries.

## Reproduction

Run the following from the extracted archive with unoptimized Python 3.11 or later. No network, external data or mathematical libraries are required for the first command.

~~~sh
python3 -B verify.py
python3 -B recompute.py angular controls terminal
python3 -B recompute.py
python3 -B make_figures.py --check
~~~

The offline verifier checks the file manifest, exact source rows and diagnostic maps. It reconstructs the harmonic normalizations, STF determinants and signed coefficients in rational arithmetic and compares them with the stored current components. It reads the formal compilation record. The two recomputation commands are optional. The first selects three stages. The second runs all twelve sequentially in temporary directories, using Bash, Clang with C++17, FLINT 3 with Arb, and GMP. Use EXTRA_FLAGS for nonstandard include and library locations. Assertions must stay enabled. The stages compare stdout byte for byte with results. The final figure check uses pdfLaTeX with TikZ, Palatino and mathpazo. It compares binary files, so the exact check depends on the TeX distribution. Omitting --check regenerates the figures in place. The reference build uses TeX Live 2022 and pdfTeX 1.40.24.

The exterior directory provides the initial dimensional, exterior and near-horizon comparison. Results of the dimensional recurrence are inputs to the exterior reading calculation. The metric directory contains the main and refined stationary solvers, the unspun metric and the weak horizon flow. The crosscheck directory contains a polynomial sphere calculation, the alternate metric construction, the power tests and direct terminal substitutions. The latter metric path reuses the stationary and dynamic ansätze and elimination. Changes to curvature, nodes and free columns do not make those assumptions independent. The early table records the 32 examples available when the formula was conjectured. The last seven rows of the stationary calculation extend those examples.

A reader with Lean 4.37.1 and matching mathlib can copy the lean directory to an empty working directory. With that directory and the mathlib build paths on LEAN_PATH, the commands below compile the original declarations, query dependencies and run both proof sensitivity suites. They generate text and local build files in the working copy. The final command is expected to return status one.

~~~sh
python3 -B compile.py >lean.json
python3 -B extra.py
lean -j2 Witness.lean
lean -j2 -DmaxErrors=2000 Extra.lean
~~~

The printed errors for changed statements are intentional. The archive includes the two sets of diagnostics and the hashes of generated source files. All 48 original declarations compiled and all 56 modified statements failed with unchanged proofs. The repaired witness for the modified inverse equation compiled. The parameterized declarations test algebra and calculus under stated assumptions. They do not prove the vacuum reduction, the harmonic integrals, branch selection or metric implementation.

The numerical crosswalk in numerals.csv records each token in the raw Poppler text stream, including references and page numbers. Its locations refer to the manuscript source archive, figure labels and auxiliary counters. It checks transcription. The physical checks are the separate rational, metric and angular comparisons above.

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
