# Angular lower bounds and band integrals

For \(m=0,\ell=0\) the ground function has fixed sign. Integrating from the nearer endpoint in \(t=\cos\theta\) gives \(|S'|\le(a\omega)^2\max S\), and \(\max S\ge1/\sqrt2\). For \(\ell=m=1\), factor off \(\sin\theta\). The analogous derivative bound follows since
\(\int_t^1 (1-s^2)ds/(1-t^2)^2=(2+t)/(3(1+t)^2)\le1\) on \([0,1]\), with reflection at the other end. The weighted norm gives \(\max v\ge\sqrt3/2\). Thus the two angular floors in (5) and (6) are valid on the whole closed interval. Regularity removes all \(m\ne0\) at the pole. Equatorial parity removes odd \(\ell-m\), leaving both lower bands there.

For the monopole the factored vector \((H R_{\rm field},H\dot R_{\rm field}/\omega)\), \(H=\sqrt A\), has a trace-free real generator. Its free part is skew and the symmetric part has norm bounded by \(|\dot H/H|+|F|L/(2A\omega)\). Singular values are reciprocal. A rotation–stretch–rotation decomposition acts on the two complex circular polarizations with moduli \(\cosh u,\sinh u\). Hence on \([w,2w]\)
\[
 |\mathcal B/\mathcal A|\le\tanh(\log(H_+/H_-)+wa^2).
\]
Only the endpoints occur because \(r\) is monotone and \(\int_1^b dr/A\le1\). This is why the estimate survives arbitrary changes of the strictly trapped interior in the explicit examples.

Use the wider band \(w=2^{-17}, R=1800\). Write \(Z_0=\log(R/b)\), with \(b\) the outer radius in this paragraph. On all six exteriors in question
\[
 0<F<1,\quad F'\ge0,\qquad 1/F\le 1+24/(r-b).
\]
For Kerr the pole coefficient \(8r/(r-r_K)\) is decreasing and at most \(4b/d<24\). For IE it is \(r^2(8r+\beta)/(r-1)^3\), decreasing with maximum \(640/27\) across the pair. Thus one may replace the original \(I\) by
\[
 I'=R(Z_0-1)+b+24(Z_0+Z_0^2/2).
\]
Indeed conjugating the stretch by the free rotation changes the generator by at most \(2\omega|s_*\dot H/H|\), with \(s_*(R)=0\). Integrating by parts gives \(\int_b^R\log(H/H_+)dr/F\). The product of segment transfer bounds divided by the total stretch is one. Integrate the constant piece with \(\log(r/b)\) exactly and use \(t/(1-e^{-t})\le1+t\) on the pole piece. The suppressed angular matrix costs at most \(d_1 e^{d_1}\), \(d_1=2wa^2/b\), by variation of constants. Consequently
\[
 E=\sqrt2(4w I'+d_1 e^{d_1}),\qquad
 |h(R)|\ge(1-E)R/H_+.
\]
The outgoing sine kernel costs \(e^{j/w}\). Since
\(\ddot H/H=FF'r/A+F^2a^2/A^2\),
one may use \(j=8/R^2+a^2/(3R^3)+(2wa)^2/R\) in Kerr from \(1-F(R)\le8/R\). For IE keep \(24/[R(R-8)]\) in place of \(8/R^2\). The infinity-incident solution and reciprocity at \(q=\omega\) give \(T=2H_+e^{j/w}/[R(1-E)]\) as a transmission cap. Set
\[
 G=\sqrt{1-T^2}-e^{2\pi w/\kappa_+}\tanh(\log(H_+/H_-)+wa^2).
\]
All six new tests have \(E<0.423,\ T<0.021,\ G>0.06\). Reverse triangle in (3) and integration of \(\omega\) give
\[
 C_0'=\frac{3w^2(1-8a^2w^2)^2G^2}{16\pi^2 A_-(e^{4\pi w/\kappa_+}-1)}.
\]
The smaller original band gives the advertised rows, including the conservative uniform \(C_0>1.7851\times10^{-17}\) with the stated envelopes. The tighter rows use the individual exteriors.

For the rotating second band take \(O=\Omega_+\), \(l=9O/20, h=11O/20\), \(F_2=F(2b)\). The total absolute potential budget is
\[
 J_e'=\frac{2h}{O}\frac b d\,b O^2+
 \frac{ha}{bF_2}+\frac{2+(ah)^2}{b}+\frac18+\frac{a^2}{3b^3}.
\]
In the near half, \((1-\Omega/O)/F=(r+b)/(r-r_K)\le b/d\) and \(|2\omega/O-1-\Omega/O|\le2h/O\). In the far half \(\Omega(2b)<2l\), giving the second term by direct integration. The angular potential contributes at most the third. For the geometric part use \(r/A\le b/A(b)=1/8\), \(\int_b^\infty F'dr=1\), and \(F\le1\). For the original band the looser estimates in [the comparison calculation](SPECTRUM.md) also hold, in particular \(F_2>1/6\).

In the scaled oscillator coordinates of (6), the transfer norm costs \(e^{J_e'/(2l)}\) with a single jump of at most \(\sqrt{h/l}\). For a unit outgoing infinity wave, the two squared endpoint norms are \(2\omega\) and \(2|q|(1+R_\rho)/|T_{\rm up}|^2\). Dropping \(R_\rho\) in the numerator and using the exterior current gives
\[
 R_\rho-1\ge(l/h)e^{-J_e'/l},\qquad
 C_1'=\frac{3(1-2(ah)^2)^2(\Omega_--h)(h-l)}{16\pi^2 A_-}
            (l/h)e^{-J_e'/l}.
\]

The paper tabulates \(4(C_0',C_1')/c_\beta^2\) rounded down. Use each refined band in place of its counterpart. Adding the two estimates for the same channel could count frequencies twice. Neither bound measures the total flux.

## Higher superradiant bands

At \(a/M=0.90\) the companion also encloses a strictly positive contribution for each \(\ell=m\) from \(2\) through \(20\). Factor out \(\sin^m\theta\). The remaining positive ground function is even. Integrating from \(t=1\) bounds its derivative by \((a\omega)^2\) times its maximum since \(\int_t^1(1-s^2)^m ds\le(1-t^2)^{m+1}\) for \(t\ge0\). Use \(h=\min(mO/2,4/(5a))\), \(l=9h/10\). The squared angular floor is \((1-(ah)^2)^2\sin^{2m}\theta/2\). Replace the first three terms of \(J_e'\) by
\[
 2b^2(mO)^2/d,\qquad
 (2h+m\Omega(2b))ma/(2bF_2),\qquad (m(m+1)+(ah)^2)/b .
\]
These follow by absolute values without the far-zone sign improvement. Replace \(l/h\) by \(l/(mO)\) and \(\Omega_--h\) by \(m\Omega_--h\) in the gain estimate. The resulting bounds are very conservative. They do not measure creation in the mixed-sign window.

As a check on sensitivity, at this same spin halve \(\rho\) and replace \(\chi\) by \(s(4(r-b+1/2))\). The overlap still lies above \(r_K\), and the exterior and cubic jet agree exactly. Take the common slice closer to \(b\) if needed. Both transfer arguments give the very same floors. Interior phases and therefore the complete integral can change. Variations confined behind the inner horizon cannot influence evolution on the strip.


## A uniform check at the moving zero

For \(\ell\ge1\) set \(n^2=\ell(\ell+1)+\omega^2\), \(u=w_r/n\), \(v=|u'|\), \(P=K/n\), with prime denoting \(x\) derivative. Here is an explicit version of [local comparison, §2](LOCAL.md). Use \(0<x\le X_*=1/32\) and \(F=-x^3 d_0(x)\). Then
\[
 P^2=u^2+x^3 h,\qquad
 h=\frac{d_0}{A}\left[\frac L{n^2}+
              \frac{rF'+F a^2/A}{n^2}\right].
\]
The independent interval check encloses the **whole collar** for each spin and each \(\beta\), with \(d_0=(3-x)/[r^2(8r+\beta)-x^3(3-x)]\). It verifies \(1/6<d_0<0.251,\ |d_0'|<2,\ 1<A<15\) and absolute geometric term inside the brackets below \(1/2000\), using \(n^2\ge2\).

If \(|u|\le1/512=y\), then \(\omega/n\le1/2+y\) and
\[
 \sqrt L/n\ge\sqrt{1-(1/2+y)^2}/(1+a^2)-a y>1/20 .
\]
Thus \(h>1/50000\). Away from this window \(h>-1/7000\) and \(x^3\le8u^2\), so \(P^2\ge u^2/2\). The upper estimate uses \(\sqrt L/n\le1+a\). Together they give
\[
  (u^2+x^3)/50000 \le P^2\le6(u^2+x^3).
\]
This test includes the moving crossing and both threshold limits without dividing by the limiting shift.

Put \(P_0^2=u^2+x^3\) and \(I_0=\int x^3(u')^2/P_0^3\,dx\) on any truncated collar. Since \(2ar\le A\), \(|u'|\le1/2,\ |u''|\le3\). Integrate \(u'(u/P_0)'\) by parts. The boundary terms cost at most 1, the integrated derivative at most \(3X_*\), and Cauchy–Schwarz gives
\[
 I_0\le 1+3X_*+\tfrac32\sqrt{I_0}\sqrt{2\sqrt{X_*}} .
\]
If \(I_0\ge3\), division by \(I_0\) bounds the right-hand ratio by less than 0.88, a contradiction. Thus \(I_0<3\) even as the truncation is removed. The other integral costs at most \(2\sqrt{X_*}\) for \(P_0\). Comparability now gives the required finite estimate for \(P\).

The term \(x^3v/P^2\) in \(\epsilon=x^3(x^{-1}+v/P)/P\) can be of order one. Discarding it would invalidate the proof. With \(\Lambda=x^{-1}+v/P\), differentiating the smooth coefficients and \(P^2\) costs \(O(\Lambda)\) per derivative relative to the symbol bounds. There is no cusp of \(v\) at a crossing since \(u'\) has fixed sign or vanishes identically. The phase derivative costs \(O(\epsilon/n)\). In the Liouville iteration the algebraic residual is \(1+\delta-(1+\delta/2)^2=-\delta^2/4\). The other two terms gain two phase derivatives. Thus every fixed iteration \(j\) gives \(\int|\delta_j|d\psi\lesssim_j n^{1-2j}\) by (8) and bounded \(\epsilon\). This estimate holds on partial intervals. At bounded \(n\), \(\ell\ge1\), one uses the first residual and finite Grönwall cost without a smallness assumption. For bounded monopole frequencies the factored system instead gives an \(O(\omega)\) derivative against an \(O(\omega^{-2})\) matrix, hence bounded differentiated density. This avoids applying an elliptic high-frequency estimate to the infrared monopole.
