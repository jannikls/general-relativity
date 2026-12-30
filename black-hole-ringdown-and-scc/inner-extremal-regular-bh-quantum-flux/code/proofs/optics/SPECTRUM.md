# Monopole theorem and interval proof

## Convention and hypotheses

Let \(a=r_->0, b=r_+>a\), use the minimally coupled massless scalar and a unit lapse, and put \(ds/dr=1/f\). Use the same real finite part for the primitive on both sides of the simple outer horizon. Assume smooth sign-definite open strips, an infinite tortoise end at each horizon, asymptotic flatness with \(f=1+O(r^{-1}), f'=O(r^{-2})\), and the matched, stationary, unsourced-at-infinity Unruh prescription of [spherical normalization, (1)–(4)](../sphere/SPECTRUM.md). For the monopole
\[
 Z_{ss}+(\omega^2-U)Z=0,\quad U=ff'/r,\quad
 N=\frac{|B+e^{-X}\rho\bar A|^2}{1-e^{-2X}},\quad
 X=\pi\omega/\kappa_+,\qquad
 a_0=\frac1{8\pi^2a^2}\int_0^\infty\omega N\,d\omega .
\]
Here \(A,B\) are the two interior coefficients from outer plus incidence, \(|A|^2-|B|^2=1\), and \(\rho\) is exterior reflection from the event end. Continuation below the event pole sends the two powers to factors \(e^{\pm X/2}\). The same formula follows from matched two-mode correlations. Use the complete characteristic covariance and commutator with no extra discrete or zero-frequency data. A smooth additive covariance on the open strip can change a local limit without changing the positive-frequency calculation. An arbitrary relative phase changes this problem. This is a horizon spectral observable. Relating the sum to a local stress requires additional analysis, as in [local comparison](../sphere/LOCAL.md).

## Infrared limit without matching at a moving cutoff

Define components by \(P+M=Z,\ i\omega(P-M)=Z_s-f Z/r\). Then
\[
 \frac{d}{dr}\binom{P}{M}
 =\begin{pmatrix}i\omega/f&1/r\\1/r&-i\omega/f\end{pmatrix}\binom{P}{M}.
\]
At fixed positive frequency these are plane components at either horizon. Remove their respective free phases. The two off-diagonals become \(e^{\mp2i\omega s}/r\). Their common absolute integral is \(D=\log(b/a)\), even for an infinitely flat inner zero. The ordered exponential is bounded termwise by \(D^j/j!\), hence dominated convergence at zero applies to the whole transfer. Integration **from b down to a** gives
\[
 A(0)=\cosh D,\qquad B(0)=-\sinh D.
\]
The same majorant split by parity gives \(|A|\le\cosh D, |B|\le\sinh D\).

On the exterior, the potential has finite first moment in \(s\). The left plus and minus Jost solutions both tend at any fixed interior point, with their derivatives, to \(r/b\) as \(\omega\downarrow0\). The right outgoing solution tends to \(r\int_s^\infty r(t)^{-2}dt\), normalized to one at infinity. To see continuity use the Volterra integral from the respective end with sine kernel bounded by the distance and differentiated kernel bounded by one. The ordered iterates on a half-line up to a fixed point are dominated by the exponential series for the first moment about that point. Both displayed zero modes solve the equation and have the indicated constant and zero derivative data at their own ends. Their Wronskian is \(-1/b\). Thus the ratio of Wronskians giving \(\rho\) tends to \(-1\), irrespective of interior degeneracy. Consequently
\[
 \boxed{\lim N/n_T=|B(0)-\overline{A(0)}|^2=(b/a)^2},\qquad
 \lim\omega N=(b/a)^2\kappa_+/(2\pi).
\]
This proves a strictly positive monopole integral. At zero reference temperature all other occupation terms are nonnegative if the same subtraction applies. There is no inference of summability from positivity. The result uses the four-dimensional radial potential and these boundary data. For example, changing the incident correlations or putting a reflecting wall outside requires starting again.

## Completing both frequency tails

For the high-frequency estimate below, the \(w\) in the signed factorization is the negative of the positive function used in SCALING.md.

Below \(l\simeq\kappa_+/40000\), \(N\le b^2(1+n_T)\) since \(|A|+|B|\le b\). The integral costs at most \(b^2l(l+\kappa_+/(2\pi))\). For the opposite tail use the whole-line trace inequality
\[
 \int_0^\infty\omega^2\log(1+|B|^2)d\omega\le \frac\pi8\int U^2 ds.
\]
For normalization compare [Killip, whole-line sum rule](https://www.math.ucla.edu/~killip/Simon_Fest_Scan.pdf#page=10), with \(E=\omega^2\) and \(2\log|a(E)|=\log(1+|B|^2)\).

Here is an independent justification. First smoothly cut off \(w=f/r\) in s and set \(U=w'+w^2\). The Schrödinger operator is nonnegative by factorization, so its analytic inverse transmission a has no upper-half-plane zeros (a zero would give a square-integrable eigenfunction). For compact support the Jost solutions are entire by the Volterra series, a is their Wronskian divided by \(2ik\) up to sign, and the zero mode \(\exp\int w\) removes the possible pole at zero. On the real line \(|a|^2=1+|B|^2\), so there are no boundary zeros either. The Volterra kernel after removing the outgoing phase is bounded by \(1/|k|\) in the upper half-plane, giving \(a=1+O(1/|k|)\). Poisson extension of the bounded continuous boundary data gives
\[
 \log|a(iy)|=\frac y\pi\int_{\mathbb R}\frac{\log|a(k)|}{k^2+y^2}\,dk.
\]
For the right Jost solution put \(m=e^{ys}Z\), \(h=m'/m\) for large y. Then \(m=1+O(y^{-1})\) uniformly and
\(h=-\int_0^\infty e^{-2yt}(U-h^2)(s+t)dt\).
The small solution in \(L^1\cap L^\infty\) follows by contraction or differentiation of the Volterra equation. Thus \(2yh\to-U\) in \(L^2\) by the approximate identity. Integrating gives \(\log a(iy)=-\int h=(\int U-\int h^2)/(2y)\). Apply monotone convergence first to \(y\log a(iy)\), then to \(y^2\) times the gap from its limit. Evenness gives the displayed factor. Removing smooth cutoffs gives \(L^2\) convergence of U and pointwise transfer convergence by \(L^1\) convergence of w. Fatou suffices.

### Independent integration

[scatter.hpp](../../numerics/optics/scatter.hpp) uses an independent [Arb/Acb wrapper](../../numerics/optics/balls.hpp). It shares the analytic radial decomposition and trace inequality with [SPECTRUM](SPECTRUM.md). Its frequency approximation is a Taylor polynomial with a residual bound instead of Chebyshev interpolation. This distinction tests interpolation, aliasing and recentering errors.

* In units \(a=1,b=4,m=8\) put \(P_*=(r-1)^3(r-4)\), \(Q=P_*+r^2(8r+d)\). Remove the common plus phase, so \(a'=b_d/r,\ b_d'=a/r-2i\omega Qb_d/P_*\). Match at 3 and 6. The same primitive on both sides is \(r+F\log|r-4|+(8-F)\log(r-1)+(24+2d+g)/(3(r-1))+g/(2(r-1)^2)\), \(F=1/(2\kappa_+),\ g=(8+d)/3\). For end solution \((u,v)\) and event solution \((a,b_d)\) form \(P=ub_d-va,\ D=u\bar a-v\bar b_d\). The numerator is the squared modulus of \(P_i-e^{-X}(P_e/D_e)e^{2i\omega(s_e-s_i)}D_i\). A common real positive end normalization cancels. We check the interior current on every cell. Above strips starting at \(4\kappa_+\) We bound the reflection by one.
* With \(r=x+hz\) clear the second equation by \(D_r=rP_*\). Its right side is \(hP_*a-2i\omega hrQb_d\). For reciprocal infinity \(r=y/z\) use \(D_r=z^2\widetilde P_*\), right side \(-z\widetilde P_*a+2i\omega y\widetilde Qb_d\) and \(za_z=-b_d\). Tildes clear \(z^{-4}\). Each frequency strip uses \(\omega=c+\Delta t,\ |t|\le1\) and degrees 0 to 19. Solve the triangular bivariate coefficient equations about the strip centre. At ordinary starts solve degree \(n-1\) in z, elsewhere degree n. For the latter the diagonal is \(nD_{r,1}+2icV_0\), with V the polynomial multiplying \(-2i\omega b_d\). The frequency shift uses the preceding t column. The series need not converge at an irregular endpoint.
* The polynomial defect includes every residual z row through \(N+5\) and the full \(t^{20}\) column from \(2i\Delta V[b_d]_{19}\). Use the sum of absolute coefficients for \(|t|\le1\). For a z monomial of degree j in the cleared second residual, divide its modulus by \((j-e+1)\min |D_r/z^e|\), where \(e=0,1,3,2\) for ordinary, event, inner and infinity. Use endpoint minima factor by factor. The first equation has only the terminal defect, which vanishes identically in reciprocal coordinates. The log-norm amplification is bounded by the endpoint radius ratio since the diagonal is imaginary. At infinity the ratio from z to 1 is \(1/z\), so use \(j-e\) in place of \(j-e+1\). Initialize there with \(a_0=(\omega/c)^3\). The first two \(b_d\) coefficients in z then have degree at most three in t, preventing nonintegrable top-column defects. The transported correction vanishes at the endpoint. We charge discarded coefficient radii at each restart.
* There are 60 strips per model from near \(\kappa_+/40000\) to \(H=5/16\), ratio at most 5/4 up to midpoint rounding. Interval Horner on **4,096** closed cells per strip bounds the integrated flux and the used trace. The IR loss at lower endpoint l is at most \(16l(l+\kappa_+/(2\pi))\). In the UV We use \(|B|\le15/8\) from parity of the ordered series, and monotonicity of \(t/\log(1+t)\) to bound that factor by 2.34. Integrate \(-f(f'/r)^2\) on 32,768 equal radial cells. With D the unused upper trace budget and \(a_T=2\pi/\kappa_+\), the cost before division by \(8\pi^2\) is at most
\[
 \frac{2}{1-e^{-a_TH}}\left(2.34\,D/H+16 e^{-a_TH}(1+a_TH)/a_T^2\right).
\]
The executable uses the tighter endpoint ratio. Directed upper bounds can change with ball radii. The verifier checks the charged totals and compares physical enclosures.
