# Verification map

The proof combines analytic arguments, exact tensor calculations, formal algebra and interval bounds. The table identifies the role of each check.

| Claim | Machine evidence | Analytic step |
|---|---|---|
| 5D electric solutions | [tensor.py](tensor.py), [electric log](logs/electric.log), [frame log](logs/frame.log) | [Gauge choice, dimensional reduction, completeness and connection formula](TOPOLOGICAL_STAR_5D_GRAVITY.md) |
| All integer degrees | [Certificate.lean](Certificate.lean), coefficient recurrence and tail induction, four concrete polynomial identities, constraints and invertibility | Differentiation of the Legendre equation, cap boundary selection and asymptotic interpretation |
| Axial obstruction | [odd log](logs/odd.log), [running log](logs/running.log), [Resonance.lean](Resonance.lean) | [Flux variables, regularity and interpretation of logs](MAGNETIC_RUNNING.md) |
| Finite response | [cover.py](cover.py) and [balls.py](balls.py) with six Arb logs | Row majorants, Cauchy interpolation error and derivative bound, detailed in the magnetic note |
| Electric sign and lower bound | [matter.py](matter.py), [fluid.py](fluid.py), Lean squares, strict source, derivative bound and matching inequalities | [TOV hypotheses, central limit, comparison and exterior normalization](FLUID_VS_ANISOTROPY.md) |
| 4D zeros | [roots.py](roots.py), [matter log](logs/matter.log), Lean sign, intermediate value and junction identities | Continuity, physical current prescription, inverse constitutive choice and regular branch |

## Lean evidence

[Lean 4.37.1 log](logs/lean.log) contains 74 theorems from `Certificate.lean` and six from `Resonance.lean`. [check_lean.sh](check_lean.sh) rejects placeholder proofs, builds both with warnings treated as errors, and enumerates the axioms of every named theorem in these two files. The only dependencies listed are `propext`, `Classical.choice` and `Quot.sound`. The Mathlib revision was `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`.

For the generated recurrence proofs set \(V=v/(r-s)\), expand \(w\) from \(r^{\ell+1}\) and \(V\) from \(r^{\ell-1}\). Multiplying through by denominators gives
\[
 r(r-s)(r-b)w''+[(b+2s)r-3sb]w'-Lrw-r^2V=0,
\]
\[
 r^3(r-s)(r-b)V''+r^2[4r^2-(3b+2s)r+sb]V'
 +r^2[(2-L)r-b]V-3Lsbw=0.
\]
At step \(n\), previously known coefficients enter with `fw, gw, fv, gv` in the file. The unknown diagonal coefficient is \(n(n-2\ell-1)\) until resonance. At resonance the derivative with respect to the radial exponent is \(-(2\ell+1)\), fixing the two log coefficients. `make_jets.py` generates explicit obligations. The four jet proofs check 48 scalar identities in total. The Python generator is outside the Lean trust boundary. The four jet statements are finite real-algebra identities. Connecting successive jets to the differential equations, excluding the irregular solutions and proving convergence require separate arguments. Lean checks the supplied identities, while their derivation from the tensor equations is separate.

## Numerical evidence

Each run uses one FLINT thread. The two Linux hosts and the arm64 host ran the same Python-FLINT 0.9.0 algorithms at 256 and 512 bits. [verify_records.py](verify_records.py) checks archival consistency including tile endpoints, point-ball overlap and root signs. Its [log](logs/verify_records.log) records 552 Chebyshev nodes and 712 verified pieces per run. These are cross-platform replays of one algorithm. Working precision does not specify the width of an interval enclosure. Read the transcript checker together with SHA256SUMS. It checks selected printed values and metadata. The live programs perform the radial and interpolation proofs.


The second [384-bit calculation](continuous.py) uses unweighted derivatives and signed polynomial tests. Its [record](logs/continuous.log) gives a separate grid with 480 nodes. For the analytic justification of the velocity norm, logarithmic majorant, Cauchy estimate and sign tests see Sec. IX of the paper. The matching equations are checked again by [independent.py](independent.py). The scalar and current root endpoints are checked using a second series in [cross.py](cross.py), whose [output](logs/cross.log) also encloses matter margins. Both matching implementations depend on the Arb library.

## Negative tests

The Lean test [mutate.sh](mutate.sh) changes 21 individual statements. Seven concern recurrence or Legendre equations, five concern the background and reconstruction, four concern resonance and five concern matter. It checks for a failure in the changed theorem and screens out parser, name, resource and type failures. [jets.sh](jets.sh) changes a diagonal coefficient in each of four generated proofs separately. The [first record](logs/mutations.log) and [second record](logs/jet_mutations.log) contain 25 mathematical rejections in total.

The [numerical tests](negative_tests.py) run in a temporary copy. Twelve changed records test the parameter partition, a point, a root sign, both outer bounds, truncation, nonempty pieces, a node count, a duplicate, a scale, a control ratio and an architecture label. Seven live numerical changes affect the log, the charge, order, radius, two matching slopes and the causal constant. A further four change the ratio cuts, length sum and denominator sign of an actual tile. All changes were rejected in the [record](logs/negative_tests.log). A positive control and four tests of the guards against disabled assertions are separate from these counts.
