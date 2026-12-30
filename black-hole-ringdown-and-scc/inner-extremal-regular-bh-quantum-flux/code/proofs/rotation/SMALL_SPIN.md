# Sending the spin to zero inside the integral

The metric has \(F=f_\beta\) on \(r\ge1\) for \(0\le a\le1/2\). The argument below concerns **sufficiently small** \(a\), with no asserted numerical extent of this neighborhood. It uses the continuous two-bank prescription on the trapped strip. It need not identify a global collapse state. The proof also covers the spherical example of [ULTRAFLAT](ULTRAFLAT.md), with the indicated change of inner estimates.

## Uniform initial data

We give details because checking (4) at \(a=0\) alone would leave a possible escaping band as \(a\to0\). Use \(n=\sqrt{\ell(\ell+1)}\), \(\ell\ge1\), and first \(0<\omega\le\epsilon n\). In the exterior put
\[
 P_e=K^2/n^2=(w_r/n)^2-(F/A)(L/n^2)-\ddot H/(H n^2).
\]
Choose a small fixed event radius \(\delta>0\), then take \(\epsilon\) and \(a\) small. There are exactly two turning points for \(q\ne0\), straddling \([4+\delta,4+2\delta]\). Here are uniformity details. At \(\omega/n=a=0\), \(P_e=-f_\beta(1+h r f_\beta')/r^2\), \(0\le h=1/n^2\le1/2\). It is strictly negative in the open exterior, has strictly negative derivative at 4, and in \(z=1/r\) has \(\partial_z P_e/z\to-2\). These strict bounds persist on fixed end collars by smoothness, including the divided derivative at zero since every correction to the squared infinity frequency begins at \(z^2\). On the intervening compact interval use the negative maximum. The uniform angular bounds follow from \(n^2\le E\le n^2+(a\omega)^2\), \(|m|\le n\). Endpoint values are \(q^2/n^2,\omega^2/n^2\). This proves the claimed turns and monotonicity on the allowed end regions. There is a fixed positive forbidden height on the cited segment.

Take the infinity-outgoing solution with arbitrary amplitude \(T\), event coefficients \(\alpha,\beta_e\) in order \(+,-\). For the two turning derivatives use
\[
 D_L=\sqrt2|q|\sqrt{|\alpha|^2+|\beta_e|^2},\qquad D_R=\sqrt2\,\omega |T| .
\]
They follow by monotonicity of \(|\dot Z|^2+K^2|Z|^2\). The real transfer between the turns has lower left entry at least \(c n\sinh(c'n)\), by positive ordered products and comparison with the fixed segment. Taking the imaginary part of its second row times the conjugate left derivative gives
\[
 \omega |T|^2\le D_L D_R/[c n\sinh(c'n)],\qquad
 |T|\le C |q|(|\alpha|+|\beta_e|)/[n\sinh(c'n)] .
\]
Combine this with \(q(|\alpha|^2-|\beta_e|^2)=\omega|T|^2\). The relative error in the equality of the two squared moduli, measured against their sum, is \(O(\omega|q|/[n^2\sinh^2(c'n)])\), uniformly below \(1/2\) by shrinking \(\epsilon,a\). Thus \(\alpha\ne0\) even in the superradiant range. Normalize it to one. Then \(\rho\) is bounded, \(|T_{\rm up}|=O(|q|/(n\sinh(c'n)))\), and \(B_T\) is rapidly decreasing in \(n\), since \(|1/(e^{2X}-1)|\le C(1+1/|q|)\).

Inside the forbidden interval \(|\dot Z|\le\max(D_L,D_R)\) by projecting along any putative maximal derivative and using real convexity where the projection is positive, concavity where it is negative. At a zero of a real projection with positive derivative that derivative is a local minimum. Comparison on the fixed segment with a hyperbolic cosine and worst initial derivative therefore gives \(Z(4+\delta)=O(|q|/n)\) and \(\dot Z(4+\delta)=O(|q|)\). The factor \(|q|\) cancels the apparent thermal singularity.

Continue this up solution below 4 along \(\zeta=\delta e^{-i\vartheta}\) after division by \(\sqrt{2q\sinh X}\). The generally complex solution on the real interior interval obtained is precisely \(Z_c\) of [SPECTRUM](SPECTRUM.md) by Frobenius continuation on the event collar. The continuation uses only this analytic collar. For the phase,
\[
 (\zeta/F)^2 P_e=(q/n)^2/F'(4)^2 -c_* \zeta+
 O\big((\epsilon+a)^2\delta+\delta^2\big),
 \qquad c_*=\frac{1+4h f_\beta'(4)}{16 f_\beta'(4)}>0 .
\]
The remainder estimate holds with a \(\vartheta\) derivative by Taylor expansion of the analytic coefficients, with real endpoint values. Its imaginary part thus costs an additional \(\sin\vartheta\). Take \((\epsilon+a)^2\ll\delta\). The square stays away from zero, its imaginary part is positive in the open arc, and the branch with positive interior square root has nonnegative real part and strictly positive integrated real part. Since \(i K\,ds_*= n\sqrt{(\zeta/F)^2P_e}\,d\vartheta\), one branch is damped forward and the other backward.

For any fixed Liouville iteration \(j\) in [LOCAL §2](LOCAL.md), bounded derivatives on the fixed arc give integrated error \(O_j(n^{1-2j})\) and phase corrections \(O_j(1/n)\) on any subarc. The initial negative-phase amplitude is \(O(n^{-1/2})\) by the two starting estimates. With \(M=\sup(|H_c|+|G_c|)\) in this basis, forward integration for \(G_c\) and backward integration for \(H_c\) give
\[
 |G_c(\pi)|\le C e^{-c n}/\sqrt n+C_j n^{1-2j}M,\qquad
 M\le C(1+|G_c(\pi)|)+C_j n^{1-2j}M.
\]
Use the real current at \(\pi\) in the second estimate. Absorption gives rapid smallness of \(G_c(\pi)\) at the chosen order. For bounded degrees use ordinary transfer around the arc for bounded data there. No division at the inner shifted threshold was used.

For \(\omega\ge\epsilon n\), take \(a\) small enough that \(q,w_r\ge\omega/2\) in the entire strip. The ordinary current precludes exterior division failure and \(|\rho|\le1\). At large frequency the initial unwanted amplitude is exponentially small. Away from the inner collar \(K/\omega\) is bounded above and below at high frequency. At the event end each residual in §2 retains a factor \(F\) since time differentiation is \(F\partial_r\). Thus integration to the infinite event end costs \(O_j(\omega^{1-2j})\) uniformly. At bounded nonzero frequencies away from the thresholds use the event Volterra solution and compact transfer. The large-frequency argument includes the monopole.

These estimates give all inverse powers in the initial comparison with any fixed-slice gapped auxiliary vacuum (choose \(j\) anew for each power). The fixed-slice argument of LOCAL §3 uses the same finite-interval estimates at this slice. In particular compact propagation gives a smooth difference by termwise differentiation. At low monopole frequency the exterior event solutions coincide at \(\omega=0\) and differ by \(O(\omega)\) on compact sets by regular-singular dependence. The infinity solution tends to the independent static decaying radial solution proportional to \(\int_r^\infty dr/\Delta\) for \(R\). For this statement the zero-energy sine kernel for the \(H\) term has finite first moment, and the \(L=O(\omega^2)\) term costs \(O(\omega)\) using \(1/\omega\) and the integrable exterior weight. The nonzero limiting Wronskian gives \(1+\rho=O(\omega)\) by taking the difference of the two event numerators. Thus the matched numerator in \(Z_c\) cancels to order \(\omega\) on compact slabs. The transmission is \(O(\omega)\) by the same Wronskian. This supplies locally integrable undifferentiated data. The signed matrix gives a positive scalar state with the canonical commutator on the strip by the event current and the bank normalization. Equivalently, in each instantaneous oscillator basis its two number entries are \(N,N+B_T\) and the squared pairing equals \(N(1+N+B_T)\), within both oscillator positivity bounds. Adding the vacuum commutator yields the positive ordered covariance.

## Limit

Estimates (8)–(9) of LOCAL hold uniformly for small \(a\), since all angular and metric constants used there can be taken on the compact small-spin set. For fixed \(\ell,m,\omega>0\) the exterior solution, angular eigenfunction squared and event matching vary continuously to zero spin by the Volterra equations, simplicity in each azimuth sector and the nonvanishing Wronskian. On the late collar \(w_r\ge\omega/2\) for sufficiently small \(a\) at this fixed label. The remaining mixing error in the variable-phase basis is \(O_{\ell m\omega}(\int_1^{1+\delta'} dr)\), uniformly as \(\delta'\downarrow0\), by the integrability argument after (2). The absolute phase may drift, while both terms selecting the same wave acquire the same phase. Hence \(J\) converges pointwise. The uniform low-mode bounds and rapidly decreasing high-mode comparison dominate the angular density, uniformly in angle. Passing through both sums and the integral gives
\[
 \lim_{a\to0} C_{\rm rot}(a,\theta)=
 \frac4{c_\beta^2}\sum_{\ell=0}^\infty
 \frac{2\ell+1}{8\pi^2}\int_0^\infty\omega N_\ell(\omega)\,d\omega .
\]
Indeed \(\sum_m S_{\ell m}^2=(2\ell+1)/2\) in this limit and \((\mathcal A,\mathcal B)=(\bar A_{\rm sph},\bar B_{\rm sph})\) for the event minus wave. This is precisely the spherical normalization. The spherical enclosures are bounds on this **limit**, with no rate in \(a\). The argument near zero does not establish exterior mode stability throughout the finite interpolation interval \(0<a<1\).
