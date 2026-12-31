# Attempts to break the argument

## Geometry and case coverage

| Test | Result |
|---|---|
| Exchange fields, scale them independently, put a principal root at infinity | Homogeneous binary forms keep all multiplicities. A rescaling of a line changes the logarithmic derivative by an exact form. |
| Try a third type II pairing | The two copies of the repeated root either go together or separate. All remaining exchanges only relabel the pair. |
| Reuse an uncorrected type III one-form identity | It fails in the X directions. The proof uses the Y restrictions and retains the bracket term that contributes the off-diagonal connection product. |
| Let expansion vanish but twist survive | The dividing quantity is the complex optical scalar. Nonzero imaginary part still permits the Held reduction. |
| Set twist or its derivative to zero | A uses the product equation for the velocity before division. B changes to the prime radial equation and computes both possible top coefficients. |
| Allow a leading coefficient to drop degree on a locus | Choose the largest coefficient nonzero somewhere and restrict there. Higher coefficients vanish as functions, so their tangential derivatives vanish. |
| Divide by a real special value in Kundt | The normalized derivative of x forbids an open x = −2. The real branch x = y is treated independently. Terms 3x+y−4 or 5x+y−6 can vanish under conjugation only at x = y = 1. |
| Ignore complex conjugation | The finite projections would lose their second curve. This is precisely where a complexified Kundt claim would outrun the proof. |
| Use the smooth Robinson converse without restrictions | The type N argument uses the vacuum-specific CR result on twisting patches and transverse isothermal coordinates on twist-free ones. |

## Wave and metric tests

* The two-extreme determinant lemma does not apply to a one-sided wave. Both entries in its nonzero disjunction vanish for that branch. Section 3.1 of [the wave proof](GENERIC_TYPE_I_AND_WAVES.md) instead commutes twice in the angular direction. The corrected intermediate angular derivative is \(EA=pu-2ru\). The final radial reduction is also in Lean.
* The calculation retains the extra curl equations of the mean field. Intermediate pivots in [wave.log](logs/wave.log) contain v and w. Their factors cancel from the determinant of the selected rows. The remaining zero branches z = 0 and 2L + 3Xab = 0 were tested with the original 16 derivative variables and differentiated branch constraints. Neither unit-ideal conclusion depends on dividing by a vanishing pivot.
* A singleton test of polynomial solvability would be invalid. For instance the equation kx = 1 has empty fiber at k = 0 and solutions at every nonzero k. The wave calculation uses a variable ratio, allowing only finitely many exceptional radii. The opposite-null argument gives its own explicit resultant.
* Schwarzschild at δ = 1 has coincident reduced eigenvalues 125/3042. The code checks that it fails the simple-spectrum test before attempting the six divisions. For each of the other three metrics the inverse Maxwell equations are substituted back through first order. Time and azimuthal amplitude dependence are both allowed. In particular vanishing meridional curl in a mixed pairing is insufficient to pass.
* The component test transported across hosts includes an exact reference square for one nonzero entry per line and the expected zero pattern of all five entries. The reference radicals and the input jets originate in the exact run. Their repetition in the ball code checks arithmetic and differentiation, with a shared geometric setup.
* Each ball exclusion also demands finite values and at least precision minus 65 bits of relative accuracy. A ball containing zero is compatible with an identity and is not by itself proof of equality.

## Compiler mutations

The [runner](lean/worker.sh) first compiles the clean file. For each mutation it checks that exactly one source line changed, executes Lean again, requires nonzero exit, and looks for a diagnostic inside the mutated theorem from the changed line onward. The individual temporary files are removed. A failed downstream theorem alone does not count.

| Changed lemma | Fault |
|---|---|
| curvatureDefect | Reverse the sign of the curvature defect |
| eliminateDerivative | Replace 3 by 4 in the key alignment |
| splitVelocity | Replace the second root coefficient 2 by 3 |
| ricciDifference | Replace 4 by 5 in the mixed term |
| movingEnd | Replace −8 by −7 |
| twistEnd | Replace 2 by 3 in the optical equation |
| polyDiff | Change the symmetric shift 6 to 5 |
| conjugateCube | Change the inferred root shift 4 to 3 |
| radialC | Change 1−a to 1+a |
| realComm | Change the forced value −1 to −2 |
| waveDetLeft | Reverse one Cramer sign |
| pureEnd | Double the coefficient of v in the differentiated equation |

All twelve were rejected. Four more variants change the D scale, N scale, zero-degree coefficient and final type alternative. See [the full transcript](evidence/lean.txt). Mutation rejection demonstrates sensitivity of the supplied proofs to changes. It need not show that each modified proposition is mathematically false. It cannot catch a convention error shared by the hypotheses and the derivation.

## Additional controls

The independent symbolic checks require the named residual to reject each of 17 single changes. The Arb variants separately alter a reference numerator, the Hessian product rule and the Held alignment factor. The three variants all reached the numerical failure test. Diagnostic text can interleave as two threads terminate. The positive runs and the variant diagnostics are separated in [the arm64 transcript](evidence/arm.txt). [Symbolic replay](evidence/algebra.txt) includes two direct coordinate controls, the corrected one-sided derivative and negative checks of the discarded polynomial and derivative.
