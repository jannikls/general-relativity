# Schwarzschild with independent slow frequencies

## Test and outcome

Start with \(a=0\) in advanced coordinates. Give each leg the time factor \(e^{\epsilon\nu_i v}\), with \(\epsilon^2=0\), and three distinct square-zero amplitudes. Use the independent rate triples \((1,3,-4)\) and \((3,-2,-1)\). They span the balanced rate plane and have no vanishing subset sum for any proper nonempty subset. Physical Fourier rates follow by complex linearity. In particular \(B_{30}\) really varies while \(m_B=0\). There is no spin leg in the solve.

The test observable is the coefficient of \(\epsilon X_1X_2X_3\) in the antisymmetric radial current with the variations labelled \(j,k\), integrated with zero total frequency. A derivative on the test variation must be retained. Removing it by assuming a static test before evaluating the current can change the answer.

[dynamic.cpp](metric/dynamic.cpp) gives the following exact multipliers, with [all components retained](metric/dynamic.dat). Each component of the result equals the listed multiplier times the corresponding spectator rate for **both** probes. The last column comes from the independently evaluated angular formula.

| Modes | 4D \(F_{jk}/\nu_i\) | \(-48\tau T\) |
|---|---:|---:|
| E22 E2−2 B30 | −8192/1575 | −8192/1575 |
| E20 E22 B3−2 | −8192/1575 | −8192/1575 |
| B21 B2−1 B30 | −1024/75 | −1024/75 |
| E22 E3−1 B2−1 | −4096/525 | −4096/525 |
| E22 E4−2 B30 | 360448/694575 | 360448/694575 |
| E22 E3−1 B4−1 | −8192/11025 | −8192/11025 |

This is 36 nonzero component comparisons and a second run for each with different static pair data. Thus the same coefficient passes a dynamical test for all five original channels. The all-rank projection in [the derivation](DERIVATION.md) uses arbitrary rates from the outset. It establishes the equality for the adiabatic exchange kernel under the stated assumptions.

## How the metric was solved

The four-dimensional code imports the shared rational type, nilpotent products, angular harmonics, incident transfer and interpolation utilities. It has its own ingoing metric, inverse, time derivatives, curvature solve and current. It does not import the horizon-flow code, the stationary pair solver as a computational step, \(T\), any \(\tau\), or the expected fluxes.

1. Work with \(g_{hv}=1,\ g_{hh}=g_{hA}=0\) and Schwarzschild body \(r=2+h,\ g_{vv}=-h/(2+h),\ \gamma=r^2q\). In the cut ansatz of [the derivation](DERIVATION.md), prescribe only the static linear \(C,\Pi\) and a choice of static pair data. Start with unknown gradient and curl coefficients of \(W\) and a scalar perturbation of \(\kappa\). The normal derivatives of \(g_{vA},g_{vv}\) are updated as the transverse metric is solved, to keep \(\Pi,\kappa\) fixed. Dropping the \(W^B\gamma'_{AB}\) and \(4\Pi_A W^A\) terms would change these data.
2. Form the actual ten \(R_{\mu\nu}\) using the metric, its inverse and all first and second partial derivatives. Bit eight is the slow derivative, separate from the three tidal bits. On each coefficient with mask \(I\) the time derivative inserts bit eight and multiplies by \(\sum_{i\in I}\nu_i\), including on angular and transverse jets. Solve in singleton then pair order. The constraint residuals are obtained by contracting the computed tensor with \(l=(0,W^x,W^y,1)\). At a new order a gradient velocity \(dY\) contributes \(-\lambda/4\) to \(R_{ll}\) in scalar projection. Next solve for \(\kappa\) from \(R_{lA}\) on \(dY\), and the transverse velocity from its projection on \(XY\). The diagonal unnormalized factors are \(-\lambda n\) and \(L n/2\), respectively, with \(n=\langle Y_mY_{-m}\rangle\). Use the time derivative of the rank-one connection in the exceptional rotation equation and choose the residual velocity frame there. At zero combined frequency this inversion would fail. Our probes avoid that case. No spin is assigned to the background. Distinguish a transported rotation charge from a freely specified static pair. For the conjugate electric pair \(E_{22},E_{2,-2}\), projection on \(Xx\) before the dipole correction gives
\[
 -\frac{16}{3}\langle s^2\rangle(2\nu_1-2\nu_2)
 =-\frac{256}{45}(\nu_1-\nu_2).
\]
   Indeed the Killing strain vanishes and only the pressure product remains. The connection coefficient multiplying \(Xx\) needed to cancel this residual is the displayed value divided by \((2/3)(\nu_1+\nu_2)\). It need not possess a joint static limit. This rank-one field is orthogonal to the magnetic test. Thus projecting the exchange is legitimate even where continuation to an unsupported stationary configuration fails.
3. For each of 18 additional angular nodes solve \(R_{AB}=0\) for the three \(\partial_h\gamma_{AB}\). The diagonal coefficient at Schwarzschild is \(-1/4\). Repeated defect correction is triangular in the nilpotent bits. Interpolate the angular dependence after multiplying by \(s^{3-(|m|\bmod2)/2}\) and differentiate the interpolation polynomial. Require a zero highest coefficient. Next solve \(R_{hA},R_{hv}\) for \(\partial_h^2g_{vA},\partial_h^2g_{vv}\), and \(R_{hh}\) for the trace of \(\partial_h^2\gamma\). The trace-free second derivative is unnecessary at the cut. The code checks every component of \(R_{\mu\nu}\) for the body, each singleton and each pair, both static and at first derivative order. It also checks the constraints at an off-grid point. These are exact node checks, with finite angular interpolation.
4. Contract \(\delta(\sqrt{|g|}g^{ab})\) directly with \(\delta(\Gamma^h_{ab}-\delta_a^h\Gamma^c_{bc})\), antisymmetrize, and use the exact sphere quadrature. There is no \(G+H_j-H_k\) substitution in this code. Only singletons and pairs enter because each variation consumes a label. At each transverse solve node compare the current before and after the normal completion. Then differentiate the inverse by \((g^{-1})'=-g^{-1}g'g^{-1}\), the density by its trace formula and the connection by the second jets. The angle-integrated first radial derivative of each current vanishes exactly. This probes the transport away from the cut.
5. Repeat after adding an independent static mode at \(\ell=\ell_j+\ell_k\) for each pair, in the area for same types and in the coexact normal connection for mixed types. Require the currents unchanged. The arbitrary coefficient is \((11-3I)/13\) for pair mask \(I\). This checks dependence on lower fields in the allowed grading. It is not a reconstruction of a particular matched exterior pair.

## Formal radial completion and its limits

For clarity one can continue the characteristic solution as a formal Taylor series. At each positive tidal order and then derivative order, contributions of lower orders are known sources. Use the covariant metric coefficients \(\gamma_{AB,n}, b_{A,n}=[h^n]g_{vA}, a_n=[h^n]g_{vv}\) in the same affine chart. Fix \(\gamma_0,b_0,a_0,b_1,a_1\) by the intrinsic solve. For \(n\ge1\) take the following three steps in sequence.

* In \([h^{n-1}]R_{AB}\) the new angular metric term is \(-\kappa_0 n^2\gamma_{AB,n}\) with \(\kappa_0=1/4\). The leading radial operator is \(-\tfrac12\partial_h(f\partial_h)\) with \(f=2\kappa_0 h+O(h^2)\). The additional term \(-n\partial_v\gamma_{AB,n}\) uses the already computed static coefficient. The angular derivatives of \(b_{A,n}\) and terms with \(a_n\) are known. All other terms involving the new angular metric have lower radial index or lower perturbation order. Compute the residual with \(\gamma_{AB,n}=0\) and divide it by \(\kappa_0 n^2\).
* In \([h^{n-1}]R_{hA}\) the new term is \(n(n+1)b_{A,n+1}/2\) from \(\partial_h^2g_{vA}/2\). Set that coefficient to minus twice the remaining residual divided by \(n(n+1)\).
* In \([h^{n-1}]R_{hv}\) the corresponding new term is \(n(n+1)a_{n+1}/2\). Use the same negative factor. Products of perturbations in these leading coefficients belong to earlier source orders.

These diagonal factors follow directly from the inverse Schwarzschild block \(g^{hv}=1,\ g^{hh}=f,\ g^{vv}=0\). They specify a residual recursion on the full Ricci tensor. The trace-free part of \(\gamma_2\), for example, is fixed by the next angular equation. To see the remaining constraints propagate, work inductively at the first unsatisfied perturbation order, where the contracted Bianchi identity uses the background connection. With \(R_{hA}=R_{hv}=R_{AB}=0\) the \(h\) identity for \(u=R_{hh}\) is
\[
 (\partial_v+\tfrac12 f\partial_h+f'+2f/r)u=0.
\]
At Taylor order \(j\) its diagonal factor is \(\kappa_0(j+2)\), so the regular series vanishes. The angular identity now gives \(\partial_h(r^2R_{vA})=0\), then the time identity gives \(\partial_h(r^2R_{vv})=0\). Their initial values follow from the null constraints. This shows how the cut solution defines a formal local vacuum branch to the orders used. The numerical test stops at the jets needed for the current and its first derivative.

There is a physical distinction between this test and a fully matched retarded three-point function. At order \(\nu\), changes to the linear static transfer of order \(\nu\) multiply another rate and drop out. Static pair freedoms of the stipulated grading drop out by type. The integrated exchange is therefore determined by leading cut data even though the full metric away from the horizon is not. No convergence theorem for the infinite radial series, radiation-zone matching, finite-frequency analytic continuation, or reconstruction of individual renormalized worldline moments follows. A time cap survives for a general unbalanced kernel. An external drive that evolves the charge frame can also introduce extra terms. A claim of universal dynamical Love numbers beyond this exchange would require those issues to be settled.
