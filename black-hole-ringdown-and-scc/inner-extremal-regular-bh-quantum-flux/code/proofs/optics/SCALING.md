# The large-separation limit of the monopole

Use the normalization in [the monopole calculation](SPECTRUM.md), with inner radius one, outer radius \(b\), mass parameter \(2M=b\), and denominator parameter 4. The proof of the equivalent is independent of the finite checks.

**Claim.** With natural logarithms and \(L=\log b\), the stationary monopole obeys
\[
 \lim_{b\to\infty}\frac{\sqrt L}{b}a_0 =
 \frac{1}{24\pi^2\sqrt{2\pi}}.
\]
The fraction above \(5\kappa_+\) tends to one. The dominant frequency scale eventually drifts as \(1/\sqrt L\) in inner units. Nothing here controls the sum over positive angular degrees. No effective threshold for the asymptotic equivalent is claimed. [An independent finite lower bound](FINITE_FLOOR.md) applies from \(b=10^8\) onwards.

## Uniform estimates

Write \(y=\log r\), \(w=-f/r>0\), and \(\alpha=\omega/w\). The rational identity
\[
 \frac1w=\frac{3-3/r+1/r^2+(r^2-3r+7-1/r)/b}
 {(1-1/r)^3(1-r/b)}
 \ge 1+\frac{r^2}{2b}
\]
follows by expansion. In fact \(3-3/r+1/r^2\ge1\) and \(r^2/2-3r+7-1/r>0\). In the bulk \(1\ll r\ll\sqrt b\) one has \(w\simeq 1/3\). The approximation \(f\simeq-b/r\) requires \(\sqrt b\ll r\ll b\).

Use **inverse** interior transport from 1 to \(b\) of a unit plus wave. The inverse of an SU(1,1) transfer has the same off-diagonal modulus. In terms of the two undemodulated plane components \(P,M\), set \(Y=(Z,H)=(P+M,i(P-M))\). Differentiating gives
\[
 Y_y=(D+\alpha J)Y,\quad D=\operatorname{diag}(1,-1),\quad
 J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad
 |B|^2=(\|Y_{\rm end}\|^2-2)/4 .
\]
At the starting end \(Y=(1,i)\) up to a common phase and a vanishing error. Only norms are needed at the far end. For complex data use \(F_k=|Z|^2+|H|^2-2k\operatorname{Re}(\bar ZH)\), equivalently the sum of the forms on the two real columns. For increasing y the phase-removed fundamental matrix and its inverse have limits at the ends because the remaining coefficient has norm one on a finite interval. Removing the skew rotation gives integrable evolution in \(y\) even where the angle diverges. Forward transport from \(r_1\) to \(r_2\) has norm at most \(r_2/r_1\), so the transport of \(Y/r\) is contractive.

Here are two improvements. For \(0\le k(y)<1\) use the positive form with diagonal entries 1 and off-diagonal entries \(-k\). Its frozen derivative is \(2(1-k\alpha)D\), and the generalized eigenvalues of \(D\) relative to this form are \(\pm(1-k^2)^{-1/2}\). Thus the logarithmic growth of its norm is bounded by
\[
 |1-k\alpha|/\sqrt{1-k^2}+ |k'|/[2(1-k)] .
\]
The variation of \(w\) on any subinterval is bounded by an absolute constant times its supremum there, since it is a rational function of bounded degree with a uniformly bounded number of monotone pieces. This argument also applies to a clipped multiple of \(w\).

* Where \(\alpha\ge A\ge2\) throughout, choose \(k=w/\omega\). Norm distortion in **either** direction is at most \(\exp(O(1/A))\), including the two changes of norm.
* For \(0<\omega\le1\), take \(k=\min(\omega/2,1/\alpha)\). Its total variation is bounded. On the unclipped part with \(k=\omega/2\), the first term is at most \((1-\omega^2/2)/\sqrt{1-\omega^2/4}\le1-\omega^2/4\). It vanishes where \(k=1/\alpha\).

Let \(R=\sqrt{b/\omega}\). For \(4/b\le\omega\le1\) use the second estimate to \(2R\), then the first for the rest. Indeed \(\alpha\ge2\) beyond \(2R\) and \(\|Y(2R)\|\le K(2R)^{1-\omega^2/4}\). Squaring, using \(\omega R^2=b\) and \(\log(2R)\ge L/2\), gives
\[
 (\omega/b)|B|^2\le K e^{-\omega^2 L/4}.
\]
Below \(4/b\) the elementary bound \(|B|\le b\) gives only \(O(1)\) integrated energy, including the thermal contribution. Indeed \(\kappa_+=O(1/b)\) and \(N\le2 b^2(1+2n_T)\). Over the whole axis the absolute difference between the integrals of \(\omega N\) and \(\omega|B|^2\) is \(O(1)\), by \(|A|,|B|\le b\) and integration of \(2 b^2\omega(n_T+\sqrt{n_T(1+n_T)})\).

For \(\omega\ge1\) the same positive form with \(k=\min(1/2,1/\alpha)\) bounds the norm up to \(r=2\sqrt b\) by \(O(b^{3/8})\), then the first estimate applies. For \(\omega\ge2\) the first estimate alone gives a uniform constant. On \([1,2]\) the integrated energy is therefore \(O(b^{3/4})\). On \([2,\infty)\) use the [trace inequality](SPECTRUM.md) with \(U=ff'/r\) (the signed factorization function there is \(-w\)) and \(|B|^2\lesssim\log(1+|B|^2)\) for bounded \(|B|\). Its cost is \(O(L)\) because
\[
 \int U^2 ds=\int_0^L w(w+w_y)^2\,dy=O(L).
\]
Indeed the numerator of \(w\) and its Euler derivative are bounded, the denominator is bounded below by one and its Euler derivative is \(O(1+r^2/b)\).

## Determining the constant

Fix \(u>0\), put \(\omega=u/\sqrt L\), and first fix a small \(\delta>0\). At \(r_0=1+\epsilon\), after a phase adjustment, \(Y/r_0=(1,i)+O(\epsilon)\) uniformly in \(b,\omega\). This follows by removing the rotation, whose eigenvector is \((1,i)\), over length \(\log r_0\). On \([r_0,\delta R]\) replace \(\alpha\) by \(3\omega\). By contraction and Duhamel the error for \(Y/r\) is bounded by a constant times
\[
 \int_{r_0}^{\delta R}|\alpha-3\omega|\,d\log r
 \le O_{\epsilon}(\omega)+O(\delta^2).
\]
For this estimate separate \([r_0,2]\), then use \(1/w-3=O(1/r+r^2/b)\) up to \(b/2\). The constant matrix \(D+3\omega J\) squares to \((1-9\omega^2)I\). Its growing projector tends to projection on the first coordinate, while the other component decays after division by \(r\). Over length \(\log(\delta R/r_0)=L/2+O_u(\log L)+O_{\delta,\epsilon}(1)\) the normalized growing multiplier tends to
\[
 d(u)=\exp(-9u^2/4).
\]
Consequently the limsup error at \(\delta R\) relative to \((d(u),0)\) in normalized variables is \(O(\epsilon+\delta^2)\), and \(\epsilon\) may be sent to zero.

For \(r=Rt\), \(\delta\le t\le T\) fixed, \(\alpha\to t^2\) uniformly. The limiting solution for \(Y/r\) regular at \(t=0\) is
\[
 d(u)\big(J_0(t^2/2),J_1(t^2/2)\big).
\]
This follows by differentiation using \(J_0'=-J_1\), \(J_1'=J_0-J_1/z\). At \(\delta\) its discrepancy from the prescribed limiting vector is \(O(\delta^2)\). Contractivity propagates this error without a factor depending on \(\delta\). Take \(b\to\infty\), then \(\delta\downarrow0\) for each fixed \(T\). Beyond \(TR\), the first norm estimate has \(A=T^2/2\) for \(T\ge2\). Since \(T^2(J_0^2+J_1^2)(T^2/2)\to4/\pi\) by the [large-argument Bessel asymptotic](https://dlmf.nist.gov/10.17.E3), taking \(T\to\infty\) gives
\[
 \lim_{b\to\infty}(\omega/b)|B|^2=\pi^{-1}e^{-9u^2/2}.
\]
The Gaussian majorant above allows dominated convergence after changing variables to \(u\) and extending the middle window by zero. Its limiting integral is \(1/(3\sqrt{2\pi})\), before the angular normalization \(1/(8\pi^2)\). This proves the claim. Any fixed multiple of \(\kappa_+\) cuts off only bounded energy. Conversely the fraction above any **fixed positive** inner-unit frequency tends to zero. This last distinction matters to the interpretation of “core scale”.

## Finite comparisons

**Direct finite transfer.** [bulk.hpp](../../numerics/optics/bulk.hpp) marches both columns for X, initialized to the identity at \(s=17/16\), to a dyadic point \(r_f\) near \(8R\). On \(r=x(1+vz)\), multiply the equations by \((1+vz)(1-r/b)(1-1/x+vz)^3\). Solve to degree 36 and integrate every residual coefficient through degree 41 against the reciprocal lower denominator \((1-r_f^{\rm step}/b)(1-1/x)^3\), where \(r_f^{\rm step}\) is the end of that step. Contractivity makes errors additive. To undo normalization multiply the computed matrix by \(r_f/s\). The missing entrance transfer and its inverse each have norm at most s. Beyond \(r_f\) take \(k=1/\alpha\), decreasing from at most \(k_f=(R/r_f)^2\). Both squared-norm losses are bounded by \((1+k_f)/(1-k_f)\) as in the finite bound. Apply both directions to the squared Frobenius norm, subtract 2, divide by \(4R^2\). The final logs use **both** the \(r_f/s\) conversion and the separate entrance cost.

At \(b=10^8,\ u=0.2\), the resulting interval is contained in \([0.0768,0.1045]\), while the limiting expression is about 0.265875. The discrepancy is real even on the wide interval. Thus the finite floor cannot be justified by simply treating the equivalent as accurate there. The additional points \(b=10^{64},10^{256}\) also exclude the limiting value at this u. No conclusion on the full relative integral error follows from one frequency.

**Extreme logarithms.** [scales.hpp](../../numerics/optics/scales.hpp) gives a separate quantitative check of the matching argument with \(L=10^{36},10^{60}\), \(T=64,256\) respectively and \(u=0.1,0.3,0.7\). These are mathematical checks far outside astrophysical applications. Set \(\epsilon=\delta=\omega^{1/3}\), \(\eta=10^{-100}\), \(\ell=\log(\delta R/r_0)\). Log comparisons verify \(b^{-1},TR/b,R^{-1},e^{-\lambda\ell}<\eta\). The algebraic identity for \(\alpha\) in the finite bound gives
\[
 \int_{r_0}^{\delta R}(D_h-3)\,dy\le
 6\log((1+\epsilon)/\epsilon)+4/\epsilon+1/(2\epsilon^2)
      +4\eta(1+1/\epsilon)^3\ell.
\]
This follows by expanding in \(1/(r-1)\). Multiply by \(\omega\), add \(3\omega\eta\ell+\delta^2/2\), divide by \(1-\eta\) and multiply by \(\sqrt2\) for the bulk Duhamel error. We enclose the growing projector \((I+(D+3\omega J)/\lambda)/2\) applied to \((1,i)\), charging \(10\eta\) for the decaying term. We add the exact small-\(\delta\) Bessel discrepancy. On the transition \(D_h\le14+32\eta\) and the limiting vector has norm at most one. The additional error is bounded by
\[
 [\omega(14+32\eta)\log(T/\delta)+\eta T^2/2]/(1-\eta).
\]
Multiply the total normalized error by T, then apply the two far-end factors with \(k_f=T^{-2}\) and include the \(-1/(2R^2)\) correction. At \(u=0.3,\ L=10^{60}\) this bounds the profile within \([0.2123011,0.2123142]\) against limit 0.21230531. These finite checks complement the limiting proof.
