# The screen, gauge and energy calculations

Primes denote a ray derivative in an affine parameter. Write the positive screen metric relative to its background as
\[
 I+\epsilon H+\epsilon^2 K,\qquad H=\begin{pmatrix}a&b\\b&-a\end{pmatrix},
 \quad Q=\mathrm{tr}(H^2),\quad k=\mathrm{tr}(K)/2.
\]
Here \(k\) denotes a scalar screen response. Work in a ray-adapted identification with the null covector fixed through this order and the optical initial data specified. Independent changes of initial twist or ray data have to be carried separately. The matrix determinant is \(1+\epsilon^2(2k-Q/2)+O(\epsilon^3)\). The coefficient in the log of the screen area is
\[
 A_2=k-Q/4 .
\]
The twist two-form is fixed in this identification. Its squared norm scales by the inverse determinant, giving \(-2W A_2\) at second order with \(W=\varpi_0^2\). The trace of the optical matrix squared is \(\vartheta^2/2+\sigma^2-\varpi^2\).

## Cancellation with twist

Set \(D f=f''+\vartheta_0 f'\). For a shear-free background with zero first expansion variation and the IRG linear perturbation, Raychaudhuri gives
\[
 -G^{[2]}_{ll}=\sigma_1^2-DQ/4-WQ/2,\qquad E_{ll}[h_2]=-Dk-2Wk.
\]
Consequently \(E+G^{[2]}=R_2\) gives
\[
 DA_2=-\sigma_1^2-2WA_2-R_2 .
\]
Here the null direction as well as its covector is held fixed in adapted coordinates. Both the derivative of \(Q\) and the separate twist correction have combined into the total area. Replacing the metric fluctuation by its mean before taking the determinant leaves only \(k\). The averaged linear term in the field equation is then sensitive to the full raw source. The Lean proof `raychaudhuri` checks the elimination in vacuum and `sourced` keeps the Ricci term.

In the screen prescription's nonaffine variable \(\partial_v=cD_l\), the second derivative carries a subtraction \(-c_r\partial_v\) on converting \(c^2D_l^2\). At the inner horizon \(c_r\to-\kappa\). Therefore a linear growth in \(Q\) survives in the raw source even though its second derivative in \(v\) vanishes. The term in the normalized source is \(-(\ddot Q+\kappa\dot Q)/(32\pi G\kappa^2)\) with the endpoint estimates of the screen prescription. The slope argument in [Proof](PROOF.md) avoids differentiating a small-o remainder.

For general regular optical data write \(z=\vartheta/2+i\omega_{\rm twist}\). The perturbative vacuum equation is \(z_2'+2z_0z_2=-z_1^2-\sigma_1^2/2\), with \(z_1\) bounded in the required subtracted correlations. For \(V=-e^{-\kappa v}\to0^-\), a smooth integrating factor approaching a nonzero constant gives \(\vartheta_2=8\pi G C_{\rm opt}/V+o(1/V)\) from the shear input. This follows by bounding the error by any fixed multiple of \(|V|^{-2}\) sufficiently near zero, integrating and taking that multiple to zero. A second integration gives \(A_2=8\pi G C_{\rm opt}\log|V|+o(|\log|V||)\). A bounded regular Ricci ambiguity has zero scaled contribution. For a state difference these steps assume the optical and constraint hypotheses of the article. The affine parameter can be rescaled by a regular factor at the endpoint without changing the leading logarithmic coefficient.

## Which quantity is invariant?

For vacuum background and linear solution, covariance of the Einstein operator along the pulled-back family gives
\[
 G^{[2]}[h+\mathcal L_Xg]-G^{[2]}[h]
 =-E[\mathcal L_Xh+\tfrac12\mathcal L_X^2g].
\]
Indeed the second-order metric jet shifts by the argument on the right, and the total quadratic coefficient stays fixed on shell. With a relationally transported ray and frame the first shear is sourced by the tidal perturbation. Background \(\Psi_0=\Psi_1=0\) kills the linear change from an infinitesimal tetrad rotation. Diffeomorphisms transport the whole experiment. A regular change of initial data propagates as a bounded homogeneous solution. Its square and its mixed term drop out after multiplication by \(V^2\) under the stated correlation estimates. This is the optical invariance used here. Lean checks the rotation and limiting implications. It does not derive the Teukolsky gauge theorem.

In a smooth null Fermi construction for each member of a classical family, \(h=\partial h=0\) on the reference ray. Quadratic Ricci terms there all contain an undifferentiated perturbation or a product of first derivatives, so they vanish. For an explicit two-polarization example, in the flat metric \(-2du\,dv+dX^T dX\) use the transverse wave \(H(v)\) and vector
\[
 \xi^u=-X^TH'X/4,\qquad \xi^v=0,\qquad \xi^A=-(HX)^A/2.
\]
The linear family \(h+\lambda\mathcal L_\xi g\) has the same tidal components \(-H''/2\) for all \(\lambda\). The exact quadratic Ricci jet has terms \(\mu\,(aa''+bb'')+\mu^2(a'^2+b'^2)/2\) with \(\mu=1-\lambda\). The [symbolic check](src/symbolic.py) derives it from the connection and verifies the compensating Lie terms. With the two scalar averages normalized as in the classical gauge calculation this gives
\[
 C_{\rm raw}(\lambda)=(2\mu-\mu^2)C_{\rm opt}-\mu S .
\]
The values at 0, 1, 2 are \(C_{\rm opt}-S,0,S-3C_{\rm opt}\). With the four-fifths numbers inserted as model inputs the last exceeds 0.25. These are conditional values of a classical gauge polynomial. Realizing those particular subtracted averages in a state requires its own construction. Extending that family to a quantum Kerr metric representative would require a controlled gauge transformation of the two-point distribution.

## What equality with canonical energy means

Take the generator current on a Killing horizon, in a horizon gauge with zero first-order expansion. Use a fixed orientation and \(K=\kappa V\partial_V\) in the following identity. For a screen component \(h\) its numerator is
\[
 \kappa V(h')^2-h(\kappa Vh')'=2\kappa V(h')^2-(\kappa Vhh')'.
\]
Summing the components and multiplying by \(1/(32\pi G)\) gives the bulk density \(\kappa V\sigma_1^2/(4\pi G)\) and a cut term with magnitude \(|\kappa V Q'|/(64\pi G)\). In an increasing affine parameter our local (102) integrand gives **minus** the final-minus-initial difference of \(\kappa V Q'/(64\pi G)\). Equations (103)–(104) of the cited preprint print a plus with their \(B\). We use the product rule above and only the magnitude of the cut term in the estimate. We make no identification of these signed finite-cut conventions. Reversing the orientation changes flux signs. The cut term has no effect on a rate if \(\dot Q=o(v)\). This follows for the stationary zero-data primitive by dominated convergence after division by \(v\), since \(|\sin(pv)/(pv)|\le1\). For other initial data the same sublinear cut estimate is required.

Choose the flux orientation positive on positive shear power. With \(|dV/dv|=\kappa|V|\), the rate per unit \(v\) and per unit background area has bulk limit
\[
 \frac{\kappa^2}{4\pi G}\lim V^2\langle\sigma_1^2\rangle
 =2\kappa^2 C_{\rm opt}.
\]
For the transverse choice \(V=-e^{-\kappa v}\), \(\partial_v=-\kappa V\partial_V\). The positive orientation above uses magnitudes in converting the shear rate. The reference cut is fixed. Hence the integrated generator flux per unit background area divided by \(2\kappa^2\Delta v\) tends to \(C_{\rm opt}\) if the same leading shear limit holds there. For a whole cut integrate the coefficient over the cut, with uniformity or domination. The factor two reflects second variation versus Taylor coefficient. Lean's `hw_derivative`, `hw_bulk_rate` and `hw_limit` keep those factors explicit.

[Hollands and Wald (99)–(105)](https://arxiv.org/pdf/1201.0463#page=27) use axisymmetry when replacing the time-translation field by the horizon generator. Individual polar modes have \(m=\pm2\). Use the generator from the start for this comparison. [Hollands, Wald and Zhang (111)–(114)](https://arxiv.org/pdf/2402.00818#page=19) distinguish a modified current by an exact form. Neither citation asserts that a local transverse Kerr observable equals a global canonical energy. Matching the generator calculation on \(U=0\) to the leading transverse law at fixed \(U>0\) requires the indicated common shear input.
