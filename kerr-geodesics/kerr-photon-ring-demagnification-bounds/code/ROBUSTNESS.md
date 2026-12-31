# Tests that could overturn the conclusions

## Physical counterexamples

| Claim under test | Check and outcome |
|---|---|
| The prograde equatorial shell endpoint minimizes $\gamma$. | The shell identity makes $q=1$ there, giving the maximum $\pi$. The cap minimum occurs at $r/M=1.0763925463\ldots$ between shell ends. The limiting rates per unit time and per polar half-period are different observables. |
| A nearly perfect circlipse means a circular shadow. | At spin 0.9999 and 17° the width anisotropy is 1.4815%, yet the specified fit has a maximum fractional residual below $1.296\times10^{-6}$. |
| Measuring $\gamma$ always resolves a size degeneracy. | [The inner-extremal twin](DISCOVERY.md) matches the full circle and $\gamma$ simultaneously. The static dCS branch also gives an exact Schwarzschild overlap. |
| Matching the angular diameter fixes $d/M$. | The [free-scale solutions](DISCOVERY.md) give exact matches after changing $\theta_g$ by roughly 0.8–2.7%. |
| $W_2/W_1=e^{-\gamma}$ independent of source. | Two [specified annuli](EHT_BHEX_CONSTRAINTS.md) in Schwarzschild give disjoint interval ratios 0.04862081 and 0.04727316. The limiting value is 0.04321392. |
| Exact separation yields a uniform instrument requirement. | The separated static families approach Schwarzschild continuously. Their minimum distance over all nonzero couplings has infimum zero. |
| The entire EFT class can be distinguished at fixed size. | The leading signal in a linear combination is proportional to the sum of the signed transverse coefficients times the couplings. It can vanish. Static dCS is already an exact counterexample. |

For the regular twin even both absolute widths can match once the source radii are allowed to vary. At known mass the half-period delay also distinguishes the pair. The lower bound also needs its spin cap. At $a/M=0.99999$ the same interior optimizer gives $\gamma\simeq0.55002444$. See [the two sign witnesses](DISCOVERY.md).

## Live numerical mutations

[Darwin](evidence/darwin.log), [Linux A](evidence/linux-a.log) and [Linux B](evidence/linux-b.log) each ran four deliberate failures after the successful 256- and 512-bit tables. The [harness](checks/arb.sh) requires both failure and the anticipated diagnostic. No production table is derived from mutated code.

| Mutation | Required diagnostic |
|---|---|
| Shift the slice seed from 0.05… to 0.04… | `IE D bracket` |
| Shift the first finite impact from 5.04… to 5.05… | `finite root` |
| Shift the twin photon radius from 2.77… to 2.78… | `twin contraction` |
| Double the scalar exponent prefactor and recompile | `edge` |

## Live formal mutations

The [formal transcript](evidence/lean.log) contains a clean build followed by nine separate failed compilations. [The generator](src/mutate.py) changes the Schwarzschild normalization, optimizer sign, shell sign, polar radius assumption, Hayward coefficient, RN comparison, strip overlap, envelope constant or finite-prefactor hypothesis. Each change must trigger a Lean diagnostic. These tests establish sensitivity of specific proofs. Rejecting a modified statement with an unchanged proof is not an independent proof of its negation.

## Independent checks

[The verifier](src/verify.py) reconstructs the six remote table digests, requires all intersections to be nonempty and checks any supplied additional intervals against them. The captured table bytes must match each remote SHA-256 digest. The [independent calculation](src/independent.py) tests the other screen representation, a different elliptic representation and the radial equation directly. It does not share the C++ implementation. Sign checks alone can miss an incorrect magnitude for the delay or rotation. The updated verifier checks both benchmark gaps, and the independent script integrates the polar equations at the benchmark. Correlated errors in common physical assumptions remain possible.

The [joint change](evidence/stress.log) reduces the angular excess by half and scales the Kerr delay by 0.995. The driver accepts the signs but the exact comparison rejects four modified rows. The [separate checks](evidence/replay.log) halve the angular excess or scale the delay on their own. Both must fail the signed regression windows. These tests are additional to the 21 prescribed rejections. Incorrect adaptive bounds, a changed witness and an altered preconditioner are also tested. Rejection of a tighter ceiling concerns the constructed certificate only.
