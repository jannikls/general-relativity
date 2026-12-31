# Attempts to break the calculation

## Edges of the cover

The integer cap is 54300000000 at scale $10^{12}$. Coordinates have scale $10^6$.

| Group | Maximum accepted | Final accepted | Next upper | Excess |
|---|---:|---:|---:|---:|
| SU(2) | 54299724861 | 54299724861 | 54300889333 | 889333 |
| SU(3) | 54299865669 | 54298522175 | 54300422666 | 422666 |

SU(3)'s largest accepted cost occurs on [2.409210, 2.409220]. Finer steps can lower successive ceilings. The verifier follows the accepted sequence and stops at the first unaccepted millionth. It checks every shared boundary, including the junctions between Lean chunks.

## Live controls

[Controls](lean/Controls.lean) and [mutants](lean/Mutants.lean) derive from the same theorem blocks. On leanhost all positive controls compiled. The modified file was required to fail with at least one error inside each of the 29 distinct source ranges. [The log](logs/lean.log) therefore intentionally contains errors from Mutants.lean. They include reducing both cover caps to one, undercharging a shared channel, halving the fourth-moment estimate, changing binomial or cumulant coefficients, increasing the adjoint minor, and claiming a larger mass from the same integer floor. [The generator](controls.py) gives each literal substitution. These test sensitivity of the proofs to the mutations. They do not prove that an alternative argument could never establish a modified statement.

[Independent exact tests](breaker.py) recompute the 90 signed 6j symbols by factorial sums and verify the weighted orthogonality matrix. Row reduction over the field of three elements gives boundary rank 14, increasing to 17 with the intersections. Direct evaluation in the Eisenstein integers verifies both moment identities on 13 signed arrays. For the last example the square of the unnormalized second sum is 3129731136 while 27 times the fourth sum is 6014130444. Replacing the fourth moment by the square of the second would underestimate it. Deleting a cell, duplicating one or raising one ceiling above the cap breaks each cover. [Exact output](logs/exact).

## Numerical controls and remaining risks

* Executions on three hosts at both precisions agree on every accepted cell and the lift. The independent character and high-norm generation at both precisions matches the 2.43 inputs. The separate shell runs agree after directed rounding and the collector takes upper envelopes.
* A local pilot of the SU(2) layers emitted numerical library warnings. Its generated overlaps were discarded. The final new layers are extracted from [the Linux generation](logs/replay.layer) and compared with that receipt by the verifier. The low-layer error analysis remains an external dependency.
* Shared code, shared tables and proof assumptions can cause common errors. Particularly useful independent reviews would target the marginal estimate on partial supports, the choice of common projected sectors for the extra minors, the T2 symmetry reductions and the area recursion. Cross-host agreement cannot settle those questions.
* The 2.43 comparison fails even after the fourth-moment improvement. No interpolation beyond the final accepted cells and no extrapolation to 1.15 or 2.60 is included.
