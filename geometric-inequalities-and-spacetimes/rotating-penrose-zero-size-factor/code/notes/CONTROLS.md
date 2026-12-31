# Failure modes, repairs and negative controls

| Attempted shortcut | Problem and disposition |
|---|---|
| Connected implies spherical | A torus is possible in principle. The fixed-ray linking argument in W §1 forces poles. |
| Treat the meridian and axial directions as principal | The mixed entry contributes twice its square. Retain it in the shear energy. |
| Use HI (5.12) for the full selected sequence | That subsequence can depend on time. Use (5.13) with first variation and equality of norms. |
| Invoke uniform time compactness from (5.8) | Energy can concentrate. Lemma P truncates linear pairings, treating both integrals on each varying bad set. |
| Drop the cutoff derivative by normal convergence | The derivative is tangential on the cylinder. Apply P and use the lack of vertical entries in the weak limit. |
| Infer the graph shear upper bound by lower semicontinuity | Wrong direction. Use the graph identity before dropping dissipation. W2 records the defect and the negative leaf-shear term. |
| Apply a classical contact-set formula at every weak obstacle | The requisite obstacle regularity does not follow from the quoted smooth case. W3 and W4 are distributional and allow singular continuous time. |
| Use a piecewise weight without checking seams | Smooth on compact slabs. The one-sided slopes obey the convex shear condition and their average is admissible. Tangential derivatives vanish a.e. on plateau levels. |
| Choose a fresh optimizer at each time | This adds an uncontrolled time derivative. Each application uses one fixed table. |
| Infer small spin from uniform leaf roundness | Control the set of large equators and the time integral of the discarded moment separately. |
| Assume uniformly bounded inverse speed | H can approach zero. The test and its logarithmic spatial derivative vanish at least linearly in y. |
| Ignore the spatial factor in the derivative cost | The cubic test has derivative bound 144 divided by the cutoff scale. The graph and cross costs together use 288 of the allowed 301. |
| Say the axial moment cannot increase at jumps | The [explicit example](JUMP_NUMERICS.md) has positive moment change and negative weighted curvature change. |
| Infer 94.17% just from squaring .533 | Both the spin split and the boundary mass theorem matter. The sharper quadratic estimate uses an independent variational calculation. |

## Live negative controls

[The driver](../formal/verify.py) checks the real declarations and their axiom reports. In a separate Lean invocation it extracts self-contained proof blocks, changes one expression in each and renames the declarations. It requires an error in each block's line interval. This is a batch of 18 distinct rejected declarations. The [mutations](../formal/mutations.py), [diagnostics](../logs/formal.mutants) and [line mapping](../logs/lean-mapping.log) change flux normalization, mixed shear, Gauss curvature, graph projection sign, graph budget, shear determinant, gradient cross term, coarea factor, kernel slope, time-bin average, BKS split, mass share, legacy quadratic target, Agmon factor, bad-time coefficient, large-spin extension, interpolation and Kerr denominator.

A rejection shows that the particular mutated proof failed. It does not show that Lean disproved every altered assertion. No syntax error or missing identifier is needed to trigger a rejection. The positive [Lean log](../logs/formal.lean) has 76 axiom reports and no warnings or proof holes.

The three sets of Arb logs share code and arithmetic software. An earlier driver ran the first job on the invoking host. The released results come from explicit SSH dispatch. Check the printed hostname when replaying. Published transcripts replace machine names with roles. The verification drivers now refuse Python optimization because disabling assertions can otherwise print PASS on altered inputs. The runs can detect execution and precision discrepancies but can share a mathematical error. The solver proposing weights is floating point and is excluded from the logical test. The complete finite-interval argument is in A §4. The jumping slice lies outside the outermost vacuum class. The numerical Kerr test initially failed due to a missing hemispherical factor, then passed under refinement after the correction. Neither experiment substitutes for the proof.
