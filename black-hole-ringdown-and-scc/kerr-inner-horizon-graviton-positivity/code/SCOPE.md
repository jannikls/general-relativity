# What is bounded

The observable is the linearized gravitational optical-shear contribution to the coefficient of $V^{-2}$ at the Cauchy horizon, with $V=-e^{-\kappa v}$, on a fixed four-dimensional subextremal Kerr background. Use the normalization of [the preceding interval](prior/Previous.md). Set $G=M=\hbar=c_{\rm light}=1$ and denote dimensionless positive spin by $a$. Both surface gravities below are positive magnitudes, including $\kappa_-$. Then
$$
d=\sqrt{1-a^2},\quad r_\pm=1\pm d,\quad
\Omega_\pm=a/(2r_\pm),\quad \kappa_\pm=d/(2r_\pm),\quad \kappa=\kappa_- .
$$
For one real field, positive frequencies and signed azimuths, the coefficient is
$$
C_{\rm opt}(a,\theta)=\frac{1}{8\pi^2 r_-\kappa^2}
\sum_{\ell=2}^\infty\sum_{m=-\ell}^{\ell}\int_0^\infty
g_{\ell m}(\theta,a\omega) E_v(\ell,m,\omega)\,d\omega,
\qquad g=|S_{+2,\ell m}|^2+|S_{-2,\ell m}|^2.
$$
Each angular function has unit squared integral in $d\cos\theta$. Reflection interchanges the squares. Both terms count at the equator. Only $m=\pm2$ contribute at the poles. The bound is pointwise in latitude after frequency integration and summation.

## Hypotheses retained throughout the chain

* **H1** assumes the stipulated bosonic Unruh state with the Hadamard property in the exterior, across the event horizon and throughout the interior $r_-<r<r_+$. H1 makes no assertion of extension through $r_-$.
* **H2** assumes the comparison state regular through that horizon and the symmetric subtraction $\coth |Y|$, where $Y=\pi(\omega-m\Omega_-)/\kappa$.
* **H3** supplies convergence and the interchanges of integration, summation, subtraction and limits used to identify the coefficient. Control of the negative part alone leaves this hypothesis necessary.

We retain the optical identification, gauge and current normalization, separated Teukolsky equations, angular self-adjoint domains, positivity of the physical spin-reversal constant, real-frequency scattering and stability, upper half-plane continuation with differentiated sectorial asymptotics, and the spectral identities and comparison lemmas in Previous and its predecessors. These include the continued trace identity in independent energy. Thresholds have no spectral atoms or contact terms.

Write $p=\omega-m\Omega_-$, $q=\omega-m\Omega_+$, $X=\pi q/\kappa_+$ and $x=(e^{2|X|}-1)^{-1}$. When $pq\ne 0$ the stipulated unit-current covariance is
$$
\frac{2E_v}{|p|}=(1+2x)(B+RA)+|\Gamma|A+
\frac{2\Re(\alpha r\bar\gamma)}{\sinh|X|}-\coth|Y|,
\qquad A=|\alpha|^2,\quad B=|\gamma|^2,\quad R=|r|^2=1-\Gamma .
$$
Here $\alpha,\gamma$ are the inner incoming row and $r$ the reflected up amplitude. The proof uses the [arithmetic assumptions](PROOF.md) and the inherited real estimates including the credited rows. The [Lean implication](UNIFIED_THEOREM.md) starts from real inequalities for abstract functions. Identifying them with these mode sums, bounding the spectrum and passing to the horizon limit remain external to Lean.

## Limits

The covered percentage measures length in the coordinate $0<a/M<1$. A population fraction would require a distribution. The result leaves $0\le a/M<12/37$ and extremality open. It gives no individual mode sign, pointwise frequency sign, unaveraged Einstein coefficient, other-field conclusion or nonlinear evolution theorem.
