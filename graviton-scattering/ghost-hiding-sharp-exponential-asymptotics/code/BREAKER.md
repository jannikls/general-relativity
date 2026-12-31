# Attempts to break the result

## Counterexamples and boundary cases

| Tempting claim | Test | Outcome |
|---|---|---|
| A one-sided upper power cap alone forces exponential negative mass | Negative atom at the gap and a positive atom very far above it | False. The dressing changes sign. Even zero UV limit allows a quadratic cost. |
| A positive constant times exp(πc) is a lower bound | the earlier note's explicit sine lift | False. The trial already gives a factor of order 1/c². |
| The source sine density is the minimizer | Compare its mean absolute oscillation and the matched contour bounds | Its asymptotic price is larger by a factor 2e/π. |
| The earlier linear program gives a certified finite-gap value | Inspect its finite grids, sign tolerances, tiny objective penalty and missing exact normalization constraint | It is a useful diagnostic. Neither continuous feasibility nor a dual spectral inequality follows from that run. |
| π needs a cap all the way to zero | First nonzero residue-test node tends to π²/4 in z | The UV-only positive band suffices. |
| One can assume a real cut after inserting a conjugate pair | Compare the pole domain with the real-cut strip | The full strip proof fails. A smaller disk argument still gives a positive rate under a two-sided bound. |
| Complex poles by themselves characterize a Lee–Wick amplitude | Include continuum compensation or change sheets | The representation has changed. A first-sheet budget and physical-state unitarity are separate questions. |
| Every softened exchange requires additional negative real spectral mass or extra poles | Entire dressing exp(−z) | False. Its growth at complex infinity invalidates the dispersion step. |
| A negative smeared slope forces a pole near the measured momentum | Increase the magnitude of a remote negative component | The slope controls a weighted integral. Localization needs an independent total budget. |
| A positive real state below the gap ruins every estimate | Check the sign of the interpolation product before integrating | The elementary bound only gaps the negative component. The sharp theorem assumes the full gap. |

## Checks that affect the prefactor

* A double threshold pole in the lifted coordinate can invalidate a uniform residue estimate. The multiplier A vanishes at iπ/2. Combine the two residues before passage to threshold. Uniform estimates on the shifted lines justify this even for an endpoint atom.
* At no point is a generic Stieltjes transform continued through its measure. The contour deformation acts on individual rational kernels.
* In the upper construction the trigonometric approximants, number of harmonics and all their constants are fixed before increasing c. The exponential slack on the real axis dominates the higher harmonics only in this order of limits.
* The variation is computed with both signs. The extra factor one half between variation and negative mass follows from the mass sum rule. Missing this factor or counting only one lifted pole changes the answer.
* The inequality for the prescribed-pole rational function uses its exact phase on the entire support. Evaluations at three points are implementation checks. Those three samples alone would be insufficient.

## Live Lean changes

The final suite has **21 of 21** proof rejections, each in a separate Lean invocation. The original source compiles without diagnostics. Changes 01–08 attack the weights, annihilation, mesh identity and decay factor. Changes 09–13 attack the local constant, divided difference, sign and integrated bound. Changes 14–18 attack the summability comparison, minimum signal, power of two, gap and rounding. Changes 19–21 attack the signed dual identity, factor two and rate transfer. See the [replacement list](mutations.txt), [results](evidence/lean/mutations.tsv) and individually numbered diagnostics in [the evidence directory](evidence/lean/).

The script rejects a missing substitution, a surviving change, a timeout and common import, parser or elaboration failures that would make the experiment inconclusive. The retained failures are unsolved goals, proof tactic failures and proof-term mismatches. Two preliminary log-base changes reached the heartbeat limit and are excluded. Changing a conclusion while keeping a proof fixed tests sensitivity of that proof. It need not make the modified proposition mathematically false. This is especially important for an asymptotic rate transfer, where a constant factor can be absorbed by further slack.

## Numerical failures investigated

A preliminary arm64 run printed 1/(16π) in the standalone limit field because the scalar call to exp accepted an ordinary arithmetic overload before conversion to the integer constructor of the ball wrapper. Linux used the Arb path. The correction passes an explicit Arb argument and checks 2.7 < e < 2.8. Both precisions were rerun on all hosts. Only the corrected data are sealed. The first mesh search also explored numerically overflowing floating-point candidates. The final heuristic restricts the search range and all rounded choices are checked independently by Arb.

The parent reports loss of precision in its mass check at c = 10. The new quadrature integrates each half-period with an analytic complex callback and a rigorous tail. The input is a real interval on which the denominator cosh does not vanish. Complex balls meeting a pole cannot supply a finite analytic enclosure. An unsuccessful integration, a lost sign in a required comparison, inadequate retained accuracy, or failure of either reconstruction check terminates the certificate.
