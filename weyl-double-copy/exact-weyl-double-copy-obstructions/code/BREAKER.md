# Attempts to break the argument

## Geometry and algebra

| Possible failure | Test and outcome |
|---|---|
| Missing root at infinity or reversed factors | Homogeneous allocations enumerate multiplicities. Lean tripleCoeffs solves both orderings directly from the five quartic coefficient conditions. |
| Gauge freedom rescues type III | A unique null rotation kills Ψ₄. A boost multiplies Ψ₃ by a nonzero weight. The [arbitrary multiplier check](logs/extra.txt) differentiates a free function of all four Kundt coordinates and recovers the same curl. |
| Mistaken one-form identity | Slot differentiation gives η(Xᵢ)=2b_{Yᵢ}. Omitting it leaves da instead of da+c∧b. The missing term is essential even when the target number happens to agree in a special frame. |
| Division by a vanishing type II discriminant | Restrict to a type II open patch. The RT case with m=0 is not divided by m. In the null-Killing calculation the vanishing prefactor cannot persist because its transverse derivative is nonzero. |
| Comparing coefficients depending on transverse complex coordinates | The coefficients in each polynomial are annihilated by one Wirtinger derivative. Repeated differentiation extracts them locally. |
| Restricting Maxwell fields to have the background symmetries | The spatial derivative along the distinguished axis is kept as an unknown. Maxwell forces the other two to vanish. Class A uses both spatial and normal closure conditions. |
| Discarding an invariant component of the flow | The proof excludes kᵢ identically zero separately. The nonzero N₁ branch derives s≠0. The zero N₁ branch includes the possibility G=0 and uses a separate constant-ratio contradiction. Direct differentiation of x checks F before projection, since a wrong ZG coefficient can preserve the projected degrees and the constant-ratio obstruction. |
| Mistaking modular evidence for a rational proof | All projection inputs and resultants are exact. Each of the z=2 and z=3 specializations preserves degrees 6 and 10. Only nonidentity of the resultant is inferred. Constant z is then treated without specialization. |
| Collision factor test at one point | The derivatives are taken before evaluation. The exclusions extend by analyticity of the explicit branches. Without that property a point test would give only a local witness. |
| Implicit frequency halving for a sum | Highest angular degree is applied to an identity cleared of square roots. The proof never expands the unknown Maxwell field in separated modes. |
| Special frequency kernel | The parity map determinant is recorded for both signs. The obstruction uses the extreme components directly. A zero of one map never implies the perturbation vanishes. |
| Analytic continuation of arbitrary wave data | The direct multimode tests stay on a local radial interval. In the extra branch B argument only a known inverse-radius determinant is continued, with the unknown data held out of that determinant. |

## Positive and negative controls

Schwarzschild gives a closed middle-component Maxwell field, and the plane wave gives a closed null field. Both metrics are checked Ricci-flat. At M=0 the separated dipole-to-quadrupole resultant vanishes. At M≠0 the static regular quadrupole operator kills a constant and fails on r. The massless check is a control for a necessary condition, not an existence proof.

The [Lean transcript](logs/lean.txt) records a clean baseline followed by ten separate compiler runs on deliberately altered files under the remote scratch directory. Every failure occurred in the expected algebra, with the displayed diagnostic. The original source remained unchanged.

| Mutation | Observed rejection |
|---|---|
| Replace −2 by −3 in the frame bracket contribution | Ring expression mismatch in curvatureDefect |
| Change −6m to −5m in the RT discriminant | Ring expression mismatch in rtDisc |
| Replace b−c by b+c in the Kasner gap | Nonzero remaining term and downstream mismatch |
| Change the forbidden gravity index from 4 to 0 | Countercase n=0 leaves False unsolved |
| Change the class A coefficient 3 to 2 | Polynomial normal forms disagree in bianchiJ |
| Replace the last zero coefficient by one | The zero-product step fails in tripleCoeffs |
| Change the indicial factor 3 to 2 | The equation no longer forces the conclusion in nkIndicial |
| Change the middle quadratic coefficient in H | The identity in constantRatioBezout fails |
| Reverse the last transport sign | Linear combination fails in waveTransport |
| Reverse the differentiated B sign | Linear combination fails in waveCommute |

The [additional calculations](logs/extended.txt) reject six altered symbolic files and give three nonzero spinor residuals. The direct class A differentiation test rejects a changed ZG coefficient even though projection degrees alone can miss it. The second program guard refuses an invocation with Python assertions disabled. Rejected proofs indicate a failed verification of the edits.

## Numerical controls

Every precision on every host ran the same workload. The tables in [arm64](logs/arm64.txt), [x86-a](logs/x86-a.txt) and [x86-b](logs/x86-b.txt) agree, including both Sylvester determinants. A nonzero test requires a finite ball excluding zero. A zero test requires finite containment and a radius at most 2^(75−precision) unless the result is exact zero. The least relative accuracy across exclusions was 218 bits at 256 and 474 bits at 512. The 14-digit printed examples have additional decimal display rounding.

The rational Kasner sweep uses u=k/17 with −512≤k≤512, omitting −34,−17,0,17 for k. The fifth exceptional parameter u=−1/2 is absent from that grid. Three axes yield 3,063 cases. The squared closure diagnostic covers both signs. The collision checks evaluate exact radical components generated in the separate symbolic calculation. The wave stress test uses 96 radii and masses with one odd and one even master jet and their sum. Each has a nonzero extreme and fails both necessary equations. The angular compatibility test has 1,728 cases. None of these sample counts supplies a continuum proof.
