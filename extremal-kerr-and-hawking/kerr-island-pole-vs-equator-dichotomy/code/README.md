# Pole-versus-Equator Spin Dichotomy for Evaporating Four-Dimensional Kerr Apparent-Horizon Entanglement-Island Protrusion Across Standard-Model Spins and Gravitons

Jannik Schilling · 31 December 2026 · Code and certificates

Start with [the reproduction guide](REPRODUCE.md) for the numerical and formal checks. [Provenance](PROVENANCE.md) identifies the prior calculations and describes the evidence files.

**For photons plus gravitons the fitted first and last contacts round to 0.8718 and 0.8737.** The independent calculation puts the first real-scalar protrusion near **0.94847 at the equator**. Pure gravitons first protrude near **0.85456 at the poles**. The photon, graviton and three massless Weyl fields give **0.89535 at the poles**.

The table describes six local spin fits on constant advanced-time cuts. “First” and “last” refer to increasing spin within each nine-knot fit. AH denotes the same-foliation marginal surface, whose outermost status is assumed. QES denotes a candidate solving the outgoing extremality equation. A smooth, nonnegative, nonzero generalized source places that solution strictly inside the adiabatic event horizon (EH) at first order. The second null equation and global saddle selection remain open. The calculation does not establish an unconditional switch for a physical evaporating black hole.

| Fields | First contact | Area equality | Last contact | First location |
|---|---:|---:|---:|---|
| graviton | .85456 | .85507 | .85523 | poles |
| photon + graviton | .87175 | .87309 | .87371 | poles |
| photon + graviton + 3 Weyl | .89535 | .89755 | .89864 | poles |
| photon | .91825 | .91835 | .91848 | equator |
| free massless SM count + graviton | .93111 | .93155 | .93176 | poles |
| real scalar | .94847 | .94874 | .94925 | equator |

## Evidence

* The integrated note gives five area switches. The angular note gives all six angular triplets, including the photon alone. [The scalar report](SCALAR_PROTRUSION_CERT.md) records direct sign tests.
* A fresh pullback and area-transport calculation gives 25 zero residuals. [The proof](PROOF.md) separates the first-order geometric result from the assumptions on the matter entropy.
* In the archived run, Darwin, Linux A and Linux B each ran 256- and 512-bit Arb. Every run covers 24 individual scattering checks, 33,536 direct quadrature nodes across eight central jobs, 97 angular response rows and the Page/sensitivity calculation. The supplemental 51,968-node endpoint sweep finished at 256 bits on all three hosts and at 512 bits on Darwin. Two further optional 512-bit runs are incomplete. Linux A returned 15 of 36 rows and Linux B returned none at that precision for this extra sweep. The independently generated spectral inputs and the direct finite quadrature are distinct. [Numerical methods](NUMERICS.md) gives the error argument and data formats.
* Lean 4.37.1 compiled 41 named declarations, including 17 independent ones, with only the standard axioms printed in [the log](evidence/lean.log). All 32 live variants failed with their unchanged proofs. [Breaker tests](BREAKER.md) explain what this checks.
* [The sensitivity diagnostic](DISCOVERY.md) preserves the local horizon flux, integrated gaps and positivity but reverses the pole and equator signs by changing the assumed entropy profile. This isolates an unresolved physical input.
* [Spin and field comparisons](GRAVITON_SM_EXTENSION.md) separate the two compositions and the AH–EH crossing. [Page-time evolution](ISOLATED_VS_ACCRETING.md) explains the 0.441 figure and the difference between isolated and accreting holes.
* [Priority](PRIORITY.md) includes the live INSPIRE forward search and arXiv reading. The starting notes already contain the spin-two results. [Scope](SCOPE.md) lists open questions.

The **continuum threshold remains uncertified**. Principal gaps are the quadrature remainder, the infinite multipole tail, the local entropy derivative and the second extremality condition. The fitted-source root intervals cover their explicitly defined numerical models. The four spin sectors enter the sums, but the table gives no isolated Weyl threshold and no classification of arbitrary mixtures. A full Standard Model claim would also require masses, interactions and a state-dependent treatment of the graviton.

## Verification

Run `python3 src/verify.py` in this directory. [Reproduction instructions](REPRODUCE.md) cover the calculations. The [run summary](evidence/verification.txt) reports the common checks and coverage of the additional endpoint sweep. The supplementary single-Weyl result is documented separately in [the power-basis calculation](records/bounds.log).
