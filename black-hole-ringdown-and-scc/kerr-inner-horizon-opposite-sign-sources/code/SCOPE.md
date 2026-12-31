# Assumptions and limits

## Mathematical inputs

* Exact subextremal Kerr, \(M=G=\hbar=1\) for the numerical comparisons. Spin labels in the logs are thousandths except in the fine runs. The convention for the quadratic variation is the coefficient of \(\epsilon^2\).
* Assume the separated state, both physical polarizations, signed radial current, real mode stability, upper continuation with differentiated sectorial asymptotics, the two real power balances and uniform summability. The manuscript gives the normalizations.
* Use the self-adjoint spin-spheroidal problem, endpoint conventions, angular residual and inertia bounds, radial recurrences and contour estimates in [Proof](PROOF.md).

## Interpretation as fields

To identify the integral with a renormalized shear observable assume the screen prescription's canonical curvature state, comparison, bulk limit and optical transport. For a metric coefficient also impose compatible metric subtraction and the screen transport hypotheses including existence of the scaled unaveraged limit. In the zero-initial-data alternative the subtraction is an optical transport prescription. Using a different subtraction requires its own mixed-data and leading-term check. No common full IRG metric parametrix, graviton Ward identities, global stationary spin-two comparison or nonlinear backreaction theorem is constructed here.

The total focusing interpretation assumes regular initial optics and the second-order vacuum constraint, including cancellation of any smooth state-independent term in the state difference. A positive subtracted shear coefficient is a statement about the specified pair of states. It is not a general positivity axiom for Wick squares. The numerical zero refers to the prescribed spectral difference. A metric zero at that spin requires the same identification throughout the bracket. The calculation concerns a bundle approaching the right branch transversely. It gives no rate along the generators of that branch.

## Verification boundary

Arb verifies numerical inequalities in the stated analytic reductions. Cross-host agreement tests portability and cannot detect a common conceptual error. SymPy checks polynomial and rational identities. Lean checks the formulas in [Screen.lean](lean/Screen.lean), using hypotheses for the real-valued bounds, analytic limits and geometric identities. The Lean kernel does not execute the C++ program or supply the physical input. The first-variation gauge family is a classical example. A singular change of gauge for a quantum field needs independent justification. The normalized generator flux is compared on a Killing horizon, with a separate leading-order matching assumption for a transverse ray.

The local uniqueness result uses the additional analytic estimates in [Monotonicity](MONOTONICITY.md), including continuation of the normalized vertical equations on the stated spin disks. This is a paper proof with computed inequalities. Both Linux runs include the twelve auxiliary values and two rounding tests at both precisions. No global sign classification below or above the bracket is inferred from sampled spins.
