# Exterior heat coefficients and one-loop matter matching on extremal Kerr

Jannik Schilling • 1 January 2027

This archive accompanies “Exact characteristic-zero extremal-Kerr exterior heat-kernel energy coefficients through a₁₈ and empirical one-loop matching constants for spin-0, 1/2, and 1 matter fields.”

## Start with the coefficients

Read `coefficients.csv` as text to preserve long integers. A row at order 2n contributes (p/π + q) μ⁻⁽²ⁿ⁻⁴⁾ to the formal large-mass energy in units G = M = 1. The last column is a ball for the coefficient. Use the p and q strings for exact calculations. The three field labels denote a real scalar, one Weyl particle and antiparticle, and a vector with two real scalar subtractions. The finite-mass continuation of the last choice is Proca minus scalar.

The integrated Weyl coefficient at order six is −2 times the scalar coefficient. Both leading Weyl terms are negative. The scalar and photon ratios of the second to first coefficients are −637/5 and −9149/10. The integral is an interior heat coefficient evaluated on the undeformed exterior. It does not settle global boundary terms or regularity of a corrected horizon.

## Reading the evidence

| Files | Contents |
| --- | --- |
| `data/inputs` | Coordinate operator and accumulated angular data. Each rows file has nu, S and A for angular indices, squared masses and the real data matrix. |
| `data/samples` | Three sets labeled alpha, beta and gamma. Each has two halves and 224 rows. Two points are shared, giving 668 distinct points. A row begins with r,y, then ten coefficients for each of the scalar, vector and Dirac bundles. |
| `data/alternative` | A disjoint set of 224 shifted-chart rows and its separately derived pair table. |
| `certificates/density-*.json` | Each term lists i,j, three raw local coefficients and two moment entries u,v such that I = u + πv. The raw integrated traces precede the field and proper-time factors. |
| `certificates/exact-*.json` | Ranks and residue checks are split between the densities and these reports. All nine modular files give 348 component comparisons. |
| `certificates/arb-*.json` | The 214 distinct angular enclosures, 21 direct and closed energy balls, accuracy and truncation tests at each precision. |
| `certificates/fit-*.json` | Tested and accepted continuation labels, law values, selected and alternative grids, retuned comparisons and withdrawals. The field codes s, d, p denote scalar, Weyl pair and photon. |
| `certificates/summary.json` | Central estimates, diagnostic spreads and explicit finite-grid perturbations. |
| `data/archive`, `data/upstream` | Comparison data and secondary control sources. The old positive Weyl constraint occurs only as a control. |
| `lean`, `logs` | Three proof modules, regeneration and live controls, kernel dependencies, numerical comparisons and independent refits. |
| `figures` | Vector drawing code and the three TeX picture sources. |
| `certificates/printed-numbers.csv` | Page and position of every numeric token in the release PDF, with comparison categories. |

## Physical scope

The real matching estimates are −5.643(10) × 10⁻⁴, −2.034(5) × 10⁻³ and −1.415(5) × 10⁻². These widths describe selected empirical variation. They have no proved coverage probability or rigorous heavy-series remainder interpretation. The independent fits start with the supplied accumulated data. No claim is made here to regenerate the spectral solvers before that stage. Light entries and intercepts in fit records are usually in thousandths. Continuation values and rational coefficients use unscaled energies.

Withholding zero mass moves the finite-mass photon estimate at μ = 1.7 by +8.44982% in the baseline and about +8.454% independently. Restoring the full angular window moves the zero-mass photon intercept to −0.014033, outside [−0.01420, −0.01410]. The photon plus three effectively massless Weyl fields gives −0.020252 with triangle half-width 0.000065 if both input bands hold. The spin-two estimate −0.43(2) is conditional and uncertified. A term c j²(j² − 1/4)(j² − 1) changes it by 45c without changing any matter value.

See [the reproduction notes](REPRODUCE.md) for executable checks. The fixed-angular-momentum interpretation, earlier heat-kernel and Kerr results, and the distinctions from thermal and area logarithms are discussed with references in the accompanying article.
