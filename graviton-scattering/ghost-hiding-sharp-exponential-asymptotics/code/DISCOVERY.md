# Results and hypotheses

If a normalized exchange softens while its additional **real signed spectral measure** is moved to arbitrarily high mass, how much cancellation must the spectrum supply? The answer changes when one permits a negative Euclidean dressing.

| Hypotheses, with fixed UV normalization | Conclusion | Evidence |
|---|---|---|
| Upper inequality only, \(d(z)\le Cz^{-\gamma}\) on \(z\ge1\) | Exact infimum grows quadratically in c. The exponential rate is zero even if \(d(\infty)=0\). | Threshold optimization and explicit two atoms |
| Uniform \(\lvert d\rvert\le Cz^{-\gamma}\), negative spectrum at or above \(c^2\), positive spectrum anywhere above zero | \(W\ge \exp(c\log 2/\sqrt{2a})/4,\ a=\max(1,18C)^{1/\gamma}\) | Unconditional measure theorem in Lean |
| Both real supports gapped, \(0\le d\le1/z\) on the UV ray | \(W_{\min}\sim e^{\pi c}/(8\pi e c^2)\) | Two paper proofs of the rate, one matching contour proof of the coefficient. Formal rate transfer conditional on mesh supply |
| Both supports gapped, positive or absolute power band | Rate \(\pi\lim n/R_n\), with a separate polynomial problem for each band | Paper characterization, including the existence of the limit |
| Complex conjugate pole terms only, positive unit band | \(\liminf c^{-1}\log(1+\sum\lvert r_j\rvert)\ge\pi/2\) for any angles | Disk argument on paper. This constant is a lower bound |
| Unrestricted UV-softened functions | No such universal residue law | Entire dressing \(e^{-z}\) |

Here c is the mass ratio \(\Lambda_g/k_*\), \(z=p_E^2/k_*^2\), \(d=p_E^2G\), and W is negative real spectral mass in units of the massless residue. The first two rows assume finite unsubtracted signed real spectral measures on positive s, with the negative part on \([c^2,\infty)\). For the general band formulas take \(C>0\) fixed and \(0<\gamma\le1\). The elementary Lean bound allows any \(\gamma>0\). The complex row assumes first-sheet conjugate terms, \(|s_j|\ge c^2\), absolutely summable residues, a well-defined UV ray and no extra remainder.

## Where the coefficient comes from

The analytic lift \(z=c^2\sinh^2w\) turns the cut into a horizontal boundary. The original cosine trial has the correct oscillation rate. Its scaled cost tends to \(1/(4\pi^2)\), while the minimum derived here is \(1/(8\pi e)\approx0.01463746\). The ratio is \(2e/\pi\). Two adjustments account for the difference.

* Varying the phase with zero change of slope at the origin redistributes the amplitude along the cut. In the variable \(u=\tanh t\) the optimal limiting log amplitude is \(-1-\log u\), with zero mean on \((0,1)\).
* Concentrating the imaginary part of the cut values near alternating extrema reduces its average absolute value. A sine polynomial with first coefficient one can approach mean absolute value \(1/2\). Higher harmonics can do this while their effect on the Euclidean axis is exponentially small.

The matching lower argument tests the same boundary weight by contour residues. The resulting coefficient is close to the earlier note's LP fit. Agreement with a fit is not the proof. At c equal to 20 the rigorous numerical interval still spans roughly \(6.98\times10^{22}\) to \(1.23\times10^{23}\).

## What remains open in this package

* An elementary finite-c formula or uniqueness theorem for the extremizing measure. The exact specification here is a limit of compact moment programs. The explicit matching densities are asymptotic.
* Closed evaluations of the fractional type constants, and sharp constants for a fixed complex ray geometry.
* Formalizing the supply of the hyperbolic rational meshes, the contour proof and the weighted polynomial limit in Lean.
* Further independent review of the analytic claims and a wider historical search. The report assigns no priority.
