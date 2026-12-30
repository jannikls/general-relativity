# Sensitivity of the proof

All decimal slacks below refer to comparison inequalities, in units of \(F\). They are not distances to the true excitation.

## Symmetries and index

* **Assume the determinant intertwiner is enough.** This only constructs odd states. The reverse bound uses the conditional sphere cost and the positive function \(D_* f_0\). At \(N=3\) the rank-deficient set can have codimension one. Odd smooth functions vanish there, so their cutoff cost tends to zero. At shifted count \(N+2\) ordinary invariant tests can be cut off because the tube volume is \(O(\epsilon^N)\). Repeated positive singular values require no excision. The symbolic check differentiates both a generic minor and the volume factor at a general full-rank diagonal section.
* **Substitute the old odd floor.** The upper bracket for the *old trial expression* \(3O-B_0\) falls short of the chosen shift in every one of the 58 rows with an odd sector. The actual odd energy is not thereby bounded above.
* **Exclude individual quartics using row permutations alone.** Equal sums do not imply the needed separate exclusions. The proof uses the full colour average of each test before taking the inner product. The fourth moment sends \(t XX^\top\) to \((SM+2M^2)/15\). At \(N=3\) dropping the rank-four subtraction leaves the single degree-four trial floor below .781, short of the required 1.057. The full proof clears 1.061 on the radial block and 1.207 on the remaining angular blocks.
* **Assume the same span at four as at three.** Direct polynomial ranks at two and three are 6 and 21 at homogeneous quartic degree. At four the analogous list has only 45 dimensions out of 55. The uncorrected two-row comparison \(G+2A\) is retained for every \(N\ge4\). No missing representation is removed by assumption.
* **Miss a low product or a tensor factor.** A separate enumeration orders the surrogate radial products and the marked products through the first omitted distribution. Antisymmetric two-column products are included. Direct coordinate differentiation on rectangular examples at every count 2–6 checks the two-mark action using an isotropic auxiliary vector. Explicit coefficient contractions after harmonic projection check every pair of allowed quartic labels. These examples challenge implementation errors. General validity rests on the differentiation and contraction formulas in the paper.

## Numerical challenges

[The challenge script](cert/breaker.py) and [the exact replay](cert/radial.py) are invoked by the default verifier.

| Challenge | Outcome |
|---|---|
| Move the first \(M=3\) lower trial up .001 without changing its node label | Rejected by the separate integer shooting routine |
| Demand one node at the original first trial | Rejected |
| Increase the required five-matrix threshold from 1.106 to 1.107 | Fails the sufficient trace inequality. The exact slack is 983/2000000, smallest of the 59 even checks |
| Duplicate a required three-matrix scalar residual vector | Strict negative definiteness fails |
| Reduce the three-matrix room from .064 to .001 on the same vectors | Strict negative definiteness fails |
| Edit the four-matrix unscaled lower or eleven-matrix normalized lower | Both rejected by the table verifier |
| Alter the two-matrix Temple numerator by one while preserving the upper sum | Rejected by separate pins on numerator and tensor test |
| Edit an upper sum, odd comparison, tail fraction, finite range or Lean shift | Five further rejections before any hash check on the edited data |

The half-grid replay determines its own terminal indices. The compiled checks use a two-fifths grid, Arb and exact series signs, then fraction-free minors and interval pivots. A conditional Gaussian integration rule independently checks the power-sum computation. The analytic tail has exact symbolic fifth and sixth moments, a power-sum cross-check at 24 counts, and positive margins over the entire interval checked by polynomial inequalities. Sampling alone would not prove the tail.

## Independent upper controls

Here \(a,b\) are the separate scalar Temple and tensor variational test integers. Their sum divided by 10000 is the strict upper bound. The verifier checks each column against the stored log and the two integers against fixed controls.

| N | Lower | a | b | Strict upper |
|---:|---:|---:|---:|---:|
| 2 | 1.139 | 1394 | 11050 | 1.2444 |
| 3 | 1.100 | 1079 | 13990 | 1.5069 |
| 4 | 1.100 | 964 | 15397 | 1.6361 |
| 5 | 1.100 | 900 | 16218 | 1.7118 |
| 6 | 1.100 | 861 | 16758 | 1.7619 |
| 7 | 1.100 | 835 | 17139 | 1.7974 |
| 8 | 1.100 | 824 | 17435 | 1.8259 |
| 9 | 1.100 | 809 | 17651 | 1.8460 |
| 10 | 1.100 | 797 | 17823 | 1.8620 |

## Formal challenges and remaining risk

All 38 unchanged proofs re-elaborated against clean imports. All 68 changed statements generated diagnostic errors in their own spans in the two clean-import runs. The three changed integer-table statements are refuted by kernel computation. Other failures show sensitivity of the supplied proofs to changes, without automatically refuting the new propositions.

The finite checks use the same mathematical reduction and test vectors. A shared error in the reduction could survive all three machines. The interpretation of the forms and the angular block decomposition are especially important when interpreting the proof. See [the precise boundary](SCOPE.md). No sensitivity test establishes optimality.
