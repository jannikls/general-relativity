# Absolute remainder and integration estimates

Notation follows [the current identity](PROOF.md). The code uses outward-rounded FLINT balls. All frequency intervals below are in physical \(\omega\). Define \(\lambda=\ell+1/2,\ S=x_0+z_0\). The trace formula implies
\[
 |\omega(N-n_-)|\le
 \omega t\,\frac{(2+|\tau|)e^{-S\omega}}
 {(1-e^{-2X})(1-e^{-2Z})}.                                      \tag{1}
\]
Either factor of the reciprocal denominator is bounded by \(1+1/(2X)\) or \(1+1/(2Z)\), respectively.

## Elliptic contour

Put \(r=1+d\cosh u,\ D=d\sinh u,\ G=r^2/D,\ v=\sqrt D\,\psi/r\). Direct differentiation gives
\[
 v_{uu}=(\lambda^2 C-\omega^2G^2)v,\qquad
 C=1+\lambda^{-2}\left[-(b+2)/r+(H+2q)/r^2-d^2/(4D^2)\right].
\]
Traverse \(u=a+i\theta\) at fixed \(y=d\cosh a>1\). This surrounds both horizons and zero. The change of basis is periodic up to a common sign, immaterial to the absolute trace. In [tail.cpp](src/tail.cpp), energy uses either \(\nu=\lambda,\ P=C-(\omega/\lambda)^2G^2\) or \(\nu=\omega,\ P=(\lambda/\omega)^2 C-G^2\). Thus \(v_{\theta\theta}=-\nu^2Pv\).

In the norm of \((g v,v_\theta/\nu)\) the logarithmic growth is at most \(\nu|P-g^2|/(2g)\) by differentiating the squared norm. Each half-circle cell uses a positive dyadic \(g\) chosen heuristically. Ball arithmetic bounds the expression throughout the cell. The other half has the same bounds in reverse order. A norm change costs \(\max(1,g_{\rm new}/g_{\rm old})\). If the product of upward ratios on the first half is \(J\), the circuit costs \(K=J^2g_{\rm first}/g_{\rm last}\). With \(I\) the sum of cell widths times upper rates without \(\nu\), doubled,
\[
 |\tau|\le 2K e^{\nu I}.
\]
The routine returns a lower bound for \(S-I\) and an upper bound for \(K\). For all \(\lambda\ge\Lambda=N+1/2\), use \(s=1/\Lambda\) and \(|b|/\lambda^2\le B=3s^2+s\sqrt{4q+9d^2s^2}\). The code boxes the coefficients of \(1/r,1/r^2,1/D^2\) separately. For individual modes it uses their actual coefficients.

## Transmission through a forbidden interval

The exterior potential is positive and single peaked for the modes used here. For finite modes [edges.cpp](src/edges.cpp) checks one sign variation in \(r^7(fU)'\) expanded at \(p\). The endpoint signs and Descartes' rule suffice. For \(\ell\ge10\), \(P_0=Lr^2-br+H>0\). The logarithmic slope \(r(\log(fU))'\) equals
\[
 r/(r-p)+r/(r-m)-4+(br-2H)/P_0.
\]
The first two derivatives sum to at most \(-2/r^2\). The absolute derivative of the last fraction times \(r^2\) is at most
\((|b|+4|H|+|bH|/L)/[L(1-(|b|+|H|)/L)^2]<2\)
using \(|b|\le 2\lambda+4,\ |H|\le4\).

Let \(M\) propagate \((\psi,\psi_x)\) from the left turning point to the right. Each of the two unit incident scattering solutions has derivative at most \(2\omega\) at either turning point. Indeed \(|\psi_x|^2+(\omega^2-V)|\psi|^2\) decreases toward the barrier on either allowed side and its endpoint value at infinity or the horizon is at most \(4\omega^2\). The absolute determinant of their initial columns is \(2\omega\sqrt t\). Taking the determinant of their initial and final derivative rows yields
\[
 M_{21}\le 4\omega/\sqrt t.
\]
All entries of a forbidden transfer are nonnegative and diagonal entries at least one, by iteration. Thus we may omit pieces when lower bounding \(M_{21}\).

In the real \(u\) variable the off-diagonal coefficients for \((\psi,\psi_x/\lambda)\) are \(\lambda G,\ \lambda[(L-b/r+H/r^2)/(\lambda^2 G)-(\omega/\lambda)^2 G]\). For \(\omega\le\lambda/10\) the routine barrier retains cells with strictly positive lower entries \(\lambda A,\lambda B_1\) uniformly from \(\Lambda\) on. Exponentiate the constant lower matrix on each width \(h\) by cosh and sinh. Each nonzero entry grows relative to its value at \(\Lambda\) by at least
\(\exp((\lambda-\Lambda)k\tanh(k\Lambda))\), \(k=h\sqrt{A B_1}\), by the logarithmic derivatives. Hence \(M_{21}\ge\lambda c e^{r_*(\lambda-\Lambda)}\) with the computed lower-column entry \(c\) and summed rate \(r_*\). The finite-mode routine transfer uses the unscaled derivative and actual coefficients.

## Paying for the entire domain

For the angular sum the three contributions in the tables already include the bound \(1/(2\pi^2m^2)\) for four real oscillators, and \(2\lambda\) for degeneracy.

* Below \(W=\lambda/10\) insert the transmission estimate into (1), drop the negative exponential and retain the factor \(\omega\) in the integral. With \(A=1/(2x_0),B=1/(2z_0)\),
  \[
  \int_0^W\omega(\omega+A)(\omega+B)\,d\omega
  \le \tfrac12 W^2(W+A)(W+B)\le\tfrac12(W+A)^2(W+B)^2.
  \]
  The half cancels the 2 in \(2\lambda\), giving exactly the low prefactor in the code. For a finite mode the looser rectangle bound without the half also suffices. The angular rate is \(2r_*-I\).
* For each hundredth \([a,e]\) in \(\omega/\lambda\) from 0.10 to 0.25, the rate is \(Sa-I\), denominator evaluated at \(a\Lambda\), and the elementary frequency integral is bounded by \((e\lambda)^2\).
* For each cell of width \(1/25\) in \(\lambda/\omega\) from 0 to 4, bound at fixed \(D_0=S-I>0\). For upper ratio \(e\), integrate the majorant from \(\lambda/e\) to infinity using \(M(D_0,t)=(1+D_0 t)e^{-D_0t}/D_0^2\). The angular rate is \(D_0/e\). Extending a cell's positive majorant beyond its support needs no scattering estimate outside the cell.

Each polynomial prefactor grows by a ratio at most \((1+1/\Lambda)^3\) per unit angular step. The code checks the full geometric ratio below one and sums it. The field min_high_rate is diagnostic. The sum uses each individual certified rate.

For retained modes, edge files give two nonnegative costs per row, including physical weights. A regular row with index \(j\) covers \([0,2^{j-10}]\) by the same transfer bound and \([F,\infty)\) by 16 inverse-frequency cells. For the middle bracket the \(\ell=9\) second channel splits the first interval in half to retain thermal decay on the upper half. Index 99 means the whole mode is bounded. Its first part goes to \(\lambda/15\), then 28 bins of width \(\lambda/150\) reach \(38\lambda/150\), then the upper estimate starts there. Each bin uses the larger frequency in the barrier test and the smaller in the thermal bound. Above bin 22 only \(t\le1\) is used. See rest and high in edges.cpp. The separate very large \(F\) and UV columns of the angular tables are supplementary checks only. They use the shifted Volterra estimate at angle 1.4 with \(J\) enlarged to the cutoff envelope and \(|A|\le J e^{J/F}e^{-1.4m^2\omega/d}/(2F)\). The edge files start exactly where the panels end.

For the supplementary check set \(s=\log((p-r)/(r-m))\), \(r=(p+m e^s)/(1+e^s)\). On \(s=u-i\theta,\ \theta=1.4\), \(x_s=r^2/(2d)\) and both parts of \(r\) are positive. Thus \(\Im x\) increases to \(-m^2\theta/(2d)\). Use \(|r|\ge m\cos(\theta/2)\) and \(\int |dr|/|r|^2=(1/m-1/p)\theta/\sin\theta\). The stripped incoming Volterra solution costs at most \(e^{J/\omega}\), since the forward exponential kernel has modulus at most one before subtraction. In the reflected coefficient integral the factor \(e^{-2i\omega x}\) supplies the indicated damping. The deformation crosses no singularity and the end arcs vanish by exponential decay of \(dr/ds\) and bounded stripped data on the closed strip. Sum \(\ell<N\) with degeneracy at most \(N^2\) per field and \(t\le1\).

## Continuity for the reported brackets

There is a convenient unoptimized uniform proof on \(0.93\le Q\le0.992\). Take \(y=3/2\), and in the unscaled energy use \(g=(\lambda^2+\omega^2|G|^2)^{1/2}\). Since \(G^2+|G|^2=2G\Re G\), the growth per unit angle is bounded by \(\omega|\Re G|+O(1)\). The integral of \(|(\log g)'|\) stays bounded since \(G\) has neither zeros nor poles on this compact family. Cauchy–Schwarz bounds the full coefficient of \(\omega\) by
\[
 2\pi\sqrt{(1+4y^2+y^4)/(y^2-d^2)}<17<S.
\]
Use \(|r|^2\le1+2y\cos\theta+y^2\). Thus the trace after thermal damping decays uniformly exponentially. For small \(\omega/\lambda\) and large \(\ell\), even a single fixed exterior radial segment, say \(3\le r\le4\), gives \(t\le C\omega^2 e^{-c\ell}\) by the transfer argument. Above that sector exponential frequency decay sums directly. For fixed finite modes \(U\) is positive throughout the exterior on this charge range. For the larger axial root use \(Lr^2-br+4q\), increasing for \(r\ge1\) and positive there since \(b\le2\ell+4\) and \(4q\ge4(0.93)^2\). The scalar uses \(2(r-q)>0\) in the monopole numerator. Thus for small enough frequency the turning points lie on the two monotone ends, uniformly by compactness, and a positive subsegment likewise supplies \(t=O(\omega^2)\) near zero. Real-frequency scattering depends continuously on charge at positive frequency by the integral equations and regular ODE dependence. Dominated convergence gives the required continuity.

## Radial balls

[The evaluator](src/modes.hpp) strips \(e^{-i\omega x}\), uses \(D_1=f y'\) for the stripped function \(y\), and balances the polynomial
\[
 {\cal P}y=r^2\Delta y''+(2r^2-2qr-2i\omega r^4)y'+(-Lr^2+br-H)y .
\]
On a radial step \(h\), match coefficients of \(h{\cal P}\) in the unit coordinate. For degree \(N\) the first unmatched index is \(N-1\) ordinarily or \(N\) at a horizon. Through \(N+3\), the sum of absolute residual coefficients divided by index plus one and by the minimum \(r^4\) bounds the integrated forcing \(S_1\). The low coefficients vanish algebraically for the exact recurrence enclosed by the balls.

At a horizon \(r_h\) the system is \(y'=D_1/f,\ D_1'=Uy+2i\omega D_1/f\). For complex frequency \(|\omega|\le W\) with \(|\arg\omega|\le\pi/4\), let \(t_0=|h|<\min(2d,r_h)\), \(B_0=1+r_{\rm other}^2/[2d(2d-t_0)]\), \(A_0=r_h^2/(2d)+t_0 B_0\), \(T_0=K U_{\rm abs}(r_h-t_0)\), using absolute coefficients and \(K=2\) (1 on the real axis). Extract the simple pole of \(1/f\). In the \(D_1\) recurrence the divisor has modulus \(|n\pm i\omega r_h^2/d|\ge n/K\). Therefore the absolute series satisfy \(Y'\le A_0 D/t,\ D'\le T_0Y+2KWB_0D\) in absolute displacement \(t\), with \(D(0)=0\). Apply Grönwall to \(Y+\sqrt{A_0/(T_0t)}D\) for the bound
\(\exp(2\sqrt{A_0 T_0 t_0}+2KWB_0t_0)\). This holds first for partial majorants. In applying it to the residual, division by \(r^4\) uses the absolute Taylor majorant \((r_h-|h|)^{-4}\) on the full displacement. Each nonnegative convolution term only increases the integration index. For the real residual multiply this bound by \(2 S_1\sqrt{A_0/(T_0t_0)}\), since integrating each forcing monomial against the extra \(t^{-1/2}\) costs a ratio at most two.

For clarity, the full disk inverse-power majorant above is needed when using the absolute Taylor convolution. The real steps can use the minimum radius along the actual interval, as in the implementation. Write the value and second-entry errors as \(\eta,\delta\), and use \(t=|r-r_h|\). Along a real step the homogeneous term \(2i\omega\delta/f\) rotates \(\delta\) and makes no contribution to its modulus derivative. The upper derivatives satisfy
\[
 (|\eta|)'\le A_0|\delta|/t,\qquad
 (|\delta|)'\le T_0|\eta|+|\mathcal F(t)| ,
\]
where \(\mathcal F\) is the residual divided by \(r^4\). Both errors vanish at the horizon and \(\delta=O(t)\). Apply the decreasing weight \(k(t)=\sqrt{A_0/(T_0 t)}\) to the second error. The integrated monomial multiplier relative to \(k(t_0)\) is \((i+1)/(i+1/2)\le2\). Thus the same terminal error formula with \(S_1\) based on the real minimum is valid even for steps with increasing radius. The exponential term \(2WB_0t_0\) can be retained as slack.

On ordinary steps the physical energy norm of \((g e,e_x)\) has growth at most \((|g^2-\omega^2|+|V|)/(2g)\) plus forcing. Use \(g^2=\omega^2+J/|\Delta x|\) with \(J=\int U_{\rm abs}|dr|\), giving exponent \(J/g\). Midpoint resets pay \((g+\omega)|\delta y|+|\delta D_1|\), with the prior energy multiplied by \(\max(1,g/g_{\rm old})\). At infinity use the opposite strip sign. Balancing inverse powers gives the recurrence in far. The last three unmatched powers integrate absolutely to the coded sum, multiplied by \(\exp(J/(2\omega))\) with \(g=\omega\). This argument does not assume convergence of the inverse-power series.

## Validated integration over each octave

Let \(I_1\) be the Wronskian of the incoming horizon solutions at \(r=1\) with the common phase removed. Let \(E\) be the Wronskian of exterior incoming horizon and outgoing infinity solutions, whose phases cancel. Then \(|I_1|^2=4\omega^2|A|^2,\ |E|^2=4\omega^2/t\). On \([a,2a]\) use the Bernstein ellipse of parameter 3, with \(\Re\omega\ge2a/3,\ |\Im\omega|\le2a/3,\ |\omega|\le7a/3\). The germ estimate applies since all integrated charges satisfy \(d<m\). For \(I_1\) use the two bounds directly.

For \(E\) start at \(r_0=p+d\) and end at \(R=8+(\ell+1)/a\). In the stripped system the norm of \((g y,D_1)\), \(g=(\ell+4)\sqrt\Delta/r^2\), grows at most at rate
\[
 (\ell+4)/\sqrt\Delta+2|\Im\omega|/f+|(\log g)'|.
\]
This follows from \(f|U|\le g^2\). Code analytic integrates the first two terms. Its variation factor \(\sqrt{\Delta(R)/\Delta(r_0)}(R/r_0)^2\) exceeds the actual variation cost by at least \((R/r_0)^2\), since both terms of \((r-1)/\Delta-2/r\) have magnitude at least \(1/r\).

For the outgoing data take the straight radial ray \(r=R+t e^{i\phi}\), with \(\theta=\max(0,-\arg\omega)\) and \(\tan\phi=(3/2)\tan\theta\). The angle of \(f\) lies between zero and
\[
 \frac{2t\sin\phi}{(1-p/R)|r|^2}\le\frac{\sin\phi}{(R-p)(1+\cos\phi)}
 \le\sin(\phi-\theta).
\]
Use the two factors \(1-p/r,1-m/r\) and \(\sin(\phi-\theta)=\sin\phi\cos\theta/3\). Thus \(\Im(\omega x)\) is nondecreasing. These rays give the analytic continuation of the outgoing germ by Volterra iteration. Locally one can use a fixed admissible ray with strict angular slack, also near real frequencies. On overlapping sectors deform one ray to the other, truncating first at a large radius. The joining arc contributes \(O(1/R_{\rm far})\) by inverse-square decay and bounded exponentials. Equivalently deform successive Volterra iterates using their uniform factorial bounds in the sector. 

With \(J=\int_R^\infty U_{\rm abs}(r)dr\), the absolute ray integral is bounded by \(J\sec\phi\), since \(d|r|/dt\ge\cos\phi\). A decreasing arc length multiplier would give a **larger** weighted average for higher inverse powers. We use the geometry of this frequency ellipse instead. Put \(v=\Re\omega/a\), \(h=|\Im\omega|/a\). The ellipse equation gives
\[
 v\ge 3/2-(5/6)\sqrt{1-9h^2/4}\ge 2/3+15h^2/16 .
\]
Thus \(v^2\ge4/9+5h^2/4\) and
\[
 \sec^2\phi\le 1+9h^2/(4v^2)\le(9/4)(v^2+h^2).
\]
For the last inequality use \(v^2\ge4/9\) on the left and the stronger bound on the right. Consequently \(\sec\phi/|\omega|\le3/(2a)\). The stripped Volterra amplitude is bounded by \(\exp(3J/(2a))\), and its stripped derivative by that bound times \(J\sec\phi\). As \(\sec\phi\le\sqrt{13}/2<(R/r_0)^2\) for the integrated charges, the previously established excess variation factor covers the derivative in the Wronskian. This proves the bound used by analytic with no change in the panel data.

[panels.cpp](src/panels.cpp) interpolates \(I_1,E,d_0=e^{-2z_0\omega}\) at \(n+1\) Chebyshev extrema. For ellipse supremum \(M\), Laurent coefficient bounds on the circle of radius 3 give a uniform error \(2M3^{-n}\) by summing the omitted Chebyshev terms and their aliases. The real flux density before angular weighting is
\[
 h=\omega\frac{|I_1|^2(1-d_0)-4\omega^2d_0}{|E|^2(1-d_0)}.
\]
Use any polynomial \(Q_0\) approximating this quotient, here the interpolant of nodal midpoints. The code stores symmetric Laurent coefficients in the Chebyshev circle variable. With \(J_1,K_1\) the squared norms of interpolated \(I_1,E\) and \(D_0\) interpolating \(d_0\), it forms every coefficient of
\[
 Q_0K_1(1-D_0)-\omega J_1(1-D_0)+4\omega^3D_0 .
\]
The coefficient absolute sum bounds the residual everywhere. Complex interpolation error \(e\) changes a squared norm with interpolated absolute bound \(b\) by at most \(e(2b+e)\). Apply the triangle inequality as in rest in panel, using \(0<1-d_0<1\). Divide by the exact denominator lower bound using \(|E|^2\ge4a^2\) or the constant Laurent coefficient minus the remaining absolute sum and interpolation error, whichever is stronger. This avoids any assumption about complex zeros of \(E\). Integrate \(Q_0\) exactly in balls using mean \(1/(1-j^2)\) for even Chebyshev degree \(j\), zero for odd, and add panel width times the uniform error. Floating step and degree choices influence efficiency only. No empirical quadrature difference enters a sign.
