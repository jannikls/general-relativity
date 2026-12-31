# Attempts to break the conclusions

## Endpoint and size checks

| Test | Result of this method |
|---|---|
| $\beta=0$ | All charged sectors vanish. Strict drift is false there. |
| .25 and .50 | Both groups pass by the continuous envelope. |
| SU(2) .612 | The $L=3$ upper-to-lower comparison is 1.05365. It fails even a factor-one test. |
| SU(3) .510 | The same comparison is 1.18072. The period-two comparison alone would pass. |
| SU(2) .80, 1.01508, 1.016 | Effective walk weights about .238, .369, .370 exceed the .2 convergence threshold. Even the original absolute walk sum is unavailable. |
| SU(3) .80, 1.01508, 1.016 | The activation moments exceed the fixed majorants. At .80 already the mean exceeds .2146 and the square exceeds .1205. |
| Odd periods | The larger cube always has even size. The smaller cube uses a charged pair argument at all $L\ge3$. No reflection tiling of a three-periodic square is required. |

The two near-endpoint [live rejections](logs/rejections.log) use both precisions. The other requested probes appear in [the main record](logs/nodeA.arb). A failed sufficient inequality says nothing decisive about the actual ratio at that coupling.

**Where errors could enter.** In SU(2) it would be invalid to assume a positive paired-loop ensemble in a frustrated background. The scaling integral applies to the unmarked sum before absolute values. In SU(3) the absence of an active chord holds only after choosing a shortest bad cycle. Dropping every chord without this condition, multiplying ordinary single-face probabilities, or simply treating the normalized site fields as Haar would all discard interactions. The period-two proof uses distinct parallel edges and the denominator of the physical partition. The small-volume trial alone bounds only a numerator.

## What the spectral test leaves out

The first rejected cells have defect upper bounds 0.054424227371 and 0.054301649944. Neither is a lower bound. The accepted SU(3) endpoint has just $1.24879\,10^{-7}$ of cap slack. The statement is sensitive to the directed rounding and the underlying recoupling inputs. The earlier values 1.01508 and 2.3841 refer to the small-purity criterion. They cannot be transferred to the all-size flux ratio by implication.

A sector fraction alone cannot control full purity. Tensor every sector on a slice with the same positive spectator spectrum. All normalized sector fractions at all time powers on that slice stay fixed, whereas $D$ increases by the spectator defect. This is a counterexample to a spectral inference alone. It does not construct a new Wilson theory. Even $z_L=e^{-L}/4$ has strict geometric drift for large sizes but zero limiting area exponent. The proof uses the trace estimate and quartic flux recursion or the separate explicit $N^2$ bound.

## Adversarial computation

* [The Lean receipt](logs/lean.log) starts with compiled positive sources, prints dependencies for 104 named theorems, compiles 20 renamed positive controls, then records actual failures for 20 changed statements. The checks include restoring the old cap, extending the last endpoint without a cell, weakening the field bound, adding another rectangle, changing powers or constants and loosening the seed. [The runner](controls.py) verifies rejection within the source span of every change. Some produce multiple diagnostics. A mutation failing its original proof establishes sensitivity of that proof, with no assertion of logical independence.
* [An independent numerical check](logs/crosscheck.log) uses site determinants instead of the reduced transverse sum. The six ratios at sizes 2, 3 and 4 agree within $7\cdot10^{-11}$ relatively. A shifted Weyl grid of order 1392 reproduces the four minimum and activation moments within $5\cdot10^{-7}$ absolutely, with smaller errors than order 696. This is a floating point diagnostic, outside the interval proof.
* The numerical core uses FLINT 3.6.0 on nodeA and 3.0.1 on both Linux hosts. Input radii for the two decimal endpoints print as $10^{-27}$ or $3\cdot10^{-27}$. The comparison checks those enclosures and then compares the remaining printed numerical rows. Identical source code can share mathematical or programming errors across architectures.
* The first MC implementation failed an SU(3) sanity check. Its results are excluded. [The corrected scan](CROSSOVER_4THEORY.md) compares ordered and disordered starts, early and late halves, and coarse and fine quadrature. The 5D endpoint difference between starts is roughly 9.57 on a log scale. Precision of the empirical sign reversal cannot be inferred solely from replicate errors.
* None of the 113 output points is an exact partition evaluation. There is only one volume step. In particular these data cannot decide how soon the finite seed condition holds for a fixed crossover coupling as time length grows.

## Remaining proof problem

A signed bound for the difference of two bulk errors, or a full-trace calculation on larger boxes in the original theory, would be needed to cross the remaining interval by the proposed route. Multiplying the certified mass rate by an arbitrarily chosen inverse lattice spacing would merely change units. No continuum limit, renormalized coupling trajectory, physical scale control or nontrivial continuum field construction is proved.
