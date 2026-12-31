# Proof of the numerical reductions

The analytic premises appear in [Scope](SCOPE.md). In particular, both horizon gaps are signed. The manuscript derives the signed row and gives a second enclosure by an independent integration method.

## 1. Common normalization

Put \(d=\sqrt{1-a^2}\), \(b=1-d\), \(r_+=1+d\), \(\kappa=d/(2b)\), \(D=2d\), \(w=\omega>0\). For \(m=\pm2\) set
\[
 K=2r_+ w-am,\quad H=2bw-am,\quad p=H/(2b),\quad
 X=\pi K/d,\quad Y=\pi H/d,\quad \sigma=(2w-am)/d .
\]
Here \(H\) is the inner radial momentum. The angular eigenvalue is \(E\) with spherical limit \(\ell(\ell+1)\), and \(Q=E+(aw)^2-2maw\). Let \(g\) denote the sum of helicity squares. At the pole only these two values of \(m\) survive. Write
\[
 f=(8\pi^2 b\kappa^2)^{-1},\quad
 C_{\rm opt}=f\sum_{m=\pm2}\sum_{\ell\ge2}\int_0^\infty g E_v\,dw.
\]

Let \(I=\operatorname{sgn}(K)|p|B\), where \(B\) is the absolute squared off-diagonal horizon connection coefficient. To avoid a division at \(K=0\), use \(J=KI\). With the angular and radial construction's determinant \(W\) of two outgoing jets \((Y_2,dY_2')\) at 1 and squared Starobinsky constant \(\mathcal C\), [a.inc](src/a.inc) computes
\[
 J=\frac{|W|^2 D^4\mathcal C}{
 2b(4H^2+D^2)(4+H^2/d^2)(d^4/4)16(D^2+K^2)(D^2+4K^2)}.
\]
The signed transmission \(\Gamma\) has the sign of \(K\). The exact row takes the form
\[
 E_v=(\Gamma/K)(J-KT),\qquad T=p/(e^{2Y}-1),\quad T(0)=\kappa/(2\pi).       \tag{1}
\]
For \(p>0\), the subtracted power divided by \(\Gamma\) is \(|p|(B-y)\). For \(p<0<K\) it is \(|p|(B-1-y)\), and for \(K<0\) it is \(-|p|(1+B+y)\), where \(y=1/(e^{2|Y|}-1)\). This proves (1) from the signed current analysis in all sectors. The values used at removable singularities follow by continuation. There are no atoms.

## 2. Exterior transmission without a pole

Here is the additional exterior calculation needed for a two-sided integral. In the summability argument's conjugate equation take the solution with horizon leading behavior \(x^{2-iK/D}\), \(x=r-r_+\). Set
\[
 v_H=x^{2-iK/D}(1+x/D)^{2+iH/D}e^{-iwx} h(t),\qquad t=-iwx .
\]
This is the future solution in the conjugate equation. The logarithmic derivative of its prefactor is \((2\Delta'-iK(r))/\Delta\), with \(K(r)=(r^2+a^2)w-am\). On the upward ray, \(t>0\), substitution gives
\[
 t(t-L)h''+(2t^2+At+B)h'+(10t+C)h=0,\quad h(0)=1,                 \tag{2}
\]
\[
 L=2idw,\quad A=6-4ir_+w,\quad B=-2wK-6idw,\quad C=6-Q-10ir_+w .
\]
The [exact checks](src/symbolic.py) include the substitution. Define \(F=t^5h\), \(A_\infty=F(+\infty)\). The outgoing solution at infinity is recessive on this ray. The growing coefficient of \(v_H/\sqrt\Delta\) in the unit incoming infinity basis has modulus \(|A_\infty|/(D^2 w^5)\). Indeed the residual power of \(x\) is \(-2-2iw\) after division by \(\sqrt\Delta\), and the real-ray normalization factors other than \(D^{-2}w^{-5}\) have modulus one. Continue the **same** powers when evaluating on the imaginary ray. This extraction uses the sectorial normalization of the outgoing infinity branch, or equivalently its Wronskian with the growing branch. Their Liouville Wronskian has modulus \(2w\). Therefore inserting \(|W_\infty|^2=4w^2|A_\infty|^2/(D^4w^{10})\) into the exterior current formula gives
\[
 \Gamma/K=\frac{(D^2+4K^2)(D^2+K^2)w^5}{4|A_\infty|^2}.            \tag{3}
\]
No flux at a horizon is normalized by numerically dividing by a zero gap.

### 2.1 Enclosing the jet at finite height

The regular power coefficients of (2) obey
\[
 n((n-1)L-B)h_n=(C+(n-1)(A+n-2))h_{n-1}+(2n+6)h_{n-2}.
\]
At the first displacement \(t=2\Im L/5\), scale each term by \(t^n\). At a subsequent step of length \(e\) let \(D_t=t(t-L), P_t=2t^2+At+B, R_t=10t+C\). With coefficients scaled by \(e^n\), the next term has numerator
\[
 -(n+1)(P_t+n D_t')e z_{n+1}
 -(R_t+nP_t'+n(n-1))e^2z_n-(2n+8)e^3 z_{n-1}
\]
and divisor \(D_t(n+1)(n+2)\). Propagate both columns to reduce interval growth. In each series the code tests the sum of absolute lag bounds, weighted successively by \(1,1/q,1/q^2\), against \(q=0.9\) after division. At the regular end use \(|(n-1)L-B|\ge(n+2)|L|\) for real parameters. The tested estimates use only constant and decreasing inverse powers of the next index. If \(M\) is the largest of the last terms with weights \(1,q,q^2\) back from degree \(N\), all later terms are bounded by \(M q^j\) at offset \(j\ge1\). The added value and scaled derivative errors are \(9M,9(N+10)M\).

### 2.2 Enclosing infinity by an adjoint residual

Write
\[
 D_t F''+(2t^2+A_1t+B_1)F'+(P+R/t)F=0,
\quad (A_1,B_1,P,R)=(A-10,B+10L,C-5A+30,-5B-30L).
\]
After dividing by \(D_t\) on \([T_0,\infty)\) let the real part of the drift be at least \(\alpha>1\), and the absolute potential at most \(\beta/t^2\). The code takes
\[
 \alpha=2-\frac{|A_1+2L|+|B_1|/T_0}{T_0-|L|},\qquad
 \beta=\frac{|P|+|R|/T_0}{1-|L|/T_0}.
\]
Variation of constants for \(F'\), absolute integration and Grönwall give
\[
 \sup|F|\le U=(|F(T_0)|+|F'(T_0)|/\alpha)e^{\beta/(\alpha T_0)},\quad
 \int|F'|\le V=(|F'(T_0)|+U\beta/T_0)/\alpha .
\]
The limit exists and \(F'\to0\) by the same damped equation.

For \(Y=\sum_{0}^N y_nt^{-n}, Z=t^{-2}\sum_{0}^N z_nt^{-n}\), differentiate \(YF+ZD_tF'\). The residual coefficients of \(F,F'\) are
\[
 Y'-Z(P+R/t),\qquad Y+(ZD_t)'-Z(2t^2+A_1t+B_1).
\]
Choose \(y_0=1,z_0=1/2,z_{-1}=0\), then
\[
 y_n=-(Pz_{n-1}+Rz_{n-2})/n,\qquad
 z_n=(y_n+(1-n-A_1)z_{n-1}+((n-1)L-B_1)z_{n-2})/2.
\]
Only two powers remain in each residual. [Ext::amplitude](src/a.inc) evaluates their absolute integral times \(U\) and supremum times \(V\), respectively. The stored coefficients are scaled by \(T_0^{-n}\). Thus the finite functional with these errors encloses \(A_\infty\), without assuming convergence of an asymptotic series.

## 3. Analytic frequency panels

This section explains the complex bounds in [c.inc](src/c.inc), [d.inc](src/d.inc) and [the fine variant](src/refine.py). The ellipse parameter is 3. Its semimajor axis is \(5/3\) times the panel half-width. Denote that disk radius by \(r\) and the midpoint by \(w_0\).

### Angular and radial factors

The spherical matrix is pentadiagonal operator. Each real solve checks inertia on both sides, the discarded block by a Schur bound and the normalized residual with two spill rows. At the pole the functional on index \(j\) is \(\sqrt{j+1/2}\) times \((-1)^{j-2}\) for \(m=2\) and times 1 for \(m=-2\). Its graph norm relative to \(1+\mathrm{diag}(j(j+1))\) is at most one by the convergent sum of squared dual weights. The orientation cancels on squaring. Include the graph error before squaring.

For complex frequency the operator perturbation has norm at most \(v=ar(4+2a(w_0+r))\). The numerical gate is \(v<0.31\ell\). A Riesz circle of radius \(g_0=3\ell/8\) about the real central eigenvalue isolates its continuation. The inertia tests exclude other eigenvalues to distance \(3\ell/4\) from the trial center and its residual is below \(10^{-14}\).

For the projection norm, let \(\Delta_0=2g_0-10^{-14}\) and \(u\) be a unit eigenvector of the perturbed operator. Write \(x=\|(1-P_0)u\|\), with \(P_0\) the true central orthogonal eigenprojection. By spectral inclusion about the self-adjoint center, \(t=|E(z)-E(w_0)|\le v\). The squared residual of \(u\) for that center at \(E(z)\) gives
\[
 v^2\ge(1-x^2)t^2+x^2(\Delta_0-t)^2\ge\Delta_0^2 x^2(1-x^2).
\]
Continuity from zero perturbation keeps \(x^2<1/2\) since \(2v<\Delta_0\). The adjoint eigenvector obeys the same bound, so their overlap in modulus is at least \(\sqrt{1-4v^2/\Delta_0^2}\ge1-v/g_0\). The latter follows on squaring from \(v/g_0<0.827\) and \(g_0\ge3/4\). Apply the eigen-equation to bound both graph norms by \(1+|E(w_0)|+g_0+4(aw_0+r)+(aw_0+r)^2\). The continued pole square is the pole functional on both sides of the rank-one spectral projection. The product of these graph bounds divided by the overlap gives `gmax`.

In complex estimates for real squared moduli, extend as \(F(z)\overline{F(\bar z)}\). Use the angular and radial construction's outgoing Frobenius recurrence with termwise absolute bounds for the complex box and full jets at real nodes. The box uses a square containing the disk. Its computed determinant bound uses the two products of value and derivative bounds. For \(H^2+h^2\) use the two lower absolute bounds on \(H\pm ih\), likewise for \(K\). The denominator in \(J\) is therefore bounded away from zero. The charge for \(p\coth(\pi p/\kappa)\) is
\[
 \kappa/\pi+\pi |p|^2/[3\kappa(1-(r/\kappa)^2)] .
\]
This follows from the partial fraction expansion of coth, using \(|p^2+n^2\kappa^2|\ge n^2\kappa^2-r^2\). Half that expression plus \(|p|/2\) bounds \(T\). These estimates give the bounds on \(g(J-KT)\), and on \(g(I-T)\) when the disk has \(\Re K>0\).

### Analytic bound on the exterior amplitude

For panels using (3), \(r<0.7w_0\), \(2r_+r<0.9d\). Begin at \(t_0=2d(w_0-r)/8\). The regular divisor in (2) has modulus at least
\(n(2d(w_0-r))(n+2-2r_+r/d)\).
Use 40 steps of the absolute recurrence with ratio 1/2 thereafter. For the larger of the last and half the penultimate term the two charges in `extmajor` safely dominate the geometric sum and its Euler derivative.

For the jet \((h,th'/s)\), \(s=\ell+2\), use independent variable \(\log t\). The matrix has rows \((0,s)\), \((-J_0/s,1-P_0)\) with
\[
 P_0=2t+A+2L+\frac{B+L(A+2L)}{t-L},\qquad J_0=t(10t+C)/(t-L).
\]
Its Hermitian part has largest eigenvalue \((u+\sqrt{u^2+v^2})/2\) for \(u=1-\Re P_0, v=|s-J_0/s|\). Both arguments are replaced by upper bounds. The supplementary estimates use \(B+L(A+2L)=L(3+iH/d)\) and
\(|t-L|^2\ge(2d(w_0-r))^2+(t-2dr)_+^2\). Integrating upper values on geometric intervals to 32 and using §2.2 gives `AM`. The bound on the drift and potential also gives uniform convergence to the limiting amplitude on the disk by the damped integral estimate on every tail. Thus the amplitude is holomorphic there. No complex-frequency physical transmission law is assumed.

### Interpolation, quadrature and real denominator errors

With a sup bound \(M\) on ellipse 3, degree-\(n-1\) first-kind root interpolation has uniform error at most \(6M/3^n\), from the coefficient bound \(2M/3^j\) and aliasing. For the \(n\)-node Gauss rule on \([-1,1]\), terms through degree \(2n-1\) integrate exactly. Each later Chebyshev polynomial has rule modulus at most 2 by positivity, and integral modulus at most \(2/(4n^2-1)\). For \(n\ge6\), the resulting error is below \(8M/9^n\). All orders meet ball inequalities. Abscissas, weights and transforms use Arb. Physical panel radii multiply the results.

On exterior panels interpolate real and imaginary parts of \(A_\infty\) separately. Add the absolute coefficient rounding radii and the absolute sum of omitted coefficients to the interpolation charge. The joint complex interpolation error alone is bounded by the same scalar estimate, since interpolation is linear with real weights and the complex function has the stated sup bound. Denote the computed polynomial by \(P_A\), its error by \(e\). In parent coordinates on a child with midpoint \(x\), half-width \(r_c\), let \(u=5r_c/3\) and \(R=1+u+\sqrt{u^2+2u}\). On this disk,
\[
 |T_j|\le R^j,\qquad |T_j'|\le j^2R^{j-1}.
\]
Indeed the ellipse coordinate based on the sum of distances to the two foci is at most \(1+u\), and the derivative follows from the second-kind polynomial. Put \(L_0\le|P_A(x)|\) and bound the complex displacement by \(d_0=u\sup|P_A'|\), using the sum over both component polynomials. Subdivide until \(2d_0<L_0\) and require \(4e<L_0\). The polynomial and its reflected conjugate stay away from zero by \(L_0-d_0\). In (3), replacing the exact squared modulus by the polynomial product gives a real multiplicative error bounded by
\[
 \eta=\left(\frac{L_0-d_0}{L_0-d_0-e}\right)^2-1
\]
relative to the computed factor.

In the coarse integral the positive envelope is obtained by replacing \(J-KT\) by \(J+(1+K^2)T\). The disk bound `M` includes the bound on both integrands. Charge \(\eta\) times the upper envelope integral. In the fine calculation interpolate \(N=g(J-KT)\) as well, with error \(\delta\). The child sup bound uses the weighted absolute sum of the interpolant coefficients. Multiply the positive integral of the approximate factor (3) by \(\delta(1+\eta)+\eta\|N_{\rm poly}\|_1\). Include the Gauss error for both integrals.

On ordinary panels separated from \(K=0\), the untransmitted approximation \(I-T\) has an absolute error bounded by
\[
 \frac{2}{e^X-1}(I+p/2).                                                \tag{4}
\]
Subtract the no-reflection expression from the covariance. The interference has magnitude at most \(2\sqrt{AB}/\sinh X\) in the twice-power convention and \(R_{\rm refl}\le1\). Apply \(2\sqrt{AB}\le A+B\), \(|p|(A+B)/2=I+p/2\) and \(\coth X-1+\mathrm{csch}\,X=2/(e^X-1)\). Integrate the positive majorant with the left endpoint in its exponential. For the fine negative-azimuth calculation use instead \(0\le\Gamma\le1\) and Cauchy–Schwarz on the squared untransmitted weighted row. The squared analytic sup bound and Gauss remainder are used before the square root.

## 4. Two-sided control using vertical comparison

Use the real vertical Wronskian invariant
\[
 M=(e^{2X}-1)R_{\rm refl}/\Gamma-1,\qquad R_{\rm refl}=1-\Gamma .
\]
The signed first-crossing identity gives this form on both sides. In the derivation in the signed current analysis the outgoing and incoming current weights have a common sign change when \(K\) changes sign. Using signed transmission in the denominator retains the same formula. Equivalently continue the identity in real frequency across the outer synchronous point after multiplying by \(\Gamma\), using (3). The algebra gives
\[
 \Gamma=(e^{2X}-1)/(e^{2X}+M),\qquad
 R_{\rm refl}=(M+1)/(e^{2X}+M).
\]
Here \(M\ge-1\) since transmission has the sign of \(K\) and \(R_{\rm refl}\ge0\). The vertical comparison bounds its modulus. Whenever the **lower** bound on \(|M|\) exceeds one, \(M\) is positive. Only such cells use this estimate.

### 4.1 An upper bound including gain

With \(h=1/M\le1\), \(y=(e^{2|Y|}-1)^{-1}\), \(n=\min(A,B)\), put \(a_0=1+h\). We claim
\[
 |E_v|\le16\left[(|p|+\kappa/\pi)h+
                  \frac{|p|}{\sinh |Y|}\sqrt h\right].                \tag{5}
\]
Here is a derivation including the case of negative transmission. Write \(r=\sqrt{R_{\rm refl}}\). For \(K>0\), set \(z=e^{-X}/r<1\). Then
\[
 (1-e^{-2X})/(1-z^2)=a_0,\quad
 \Gamma/(1-z^2)=\Gamma+h,\quad \Gamma z^2/(1-z^2)=h .
\]
Apply the reverse triangle inequality to the continued amplitudes in the signed current analysis, whose incoming power is \(R_{\rm refl} y\) for \(p<0\) and \(R_{\rm refl}(1+y)\) for \(p>0\). For \(p<0\) it gives
\(\sqrt n\le z\sqrt{1+n}+\sqrt{1-z^2}\sqrt{a_0 y}\).
For \(p>0\) it gives
\(\sqrt{1+n}\le z\sqrt n+\sqrt{1-z^2}\sqrt{a_0(1+y)}\).
Solving the two quadratics in \(\sqrt n\) yields
\[
 \sqrt{(1-z^2)n}\le
 \begin{cases}
 \sqrt{a_0y}+z\sqrt{1+a_0y}, &p<0,\\
 z\sqrt{a_0(1+y)}+\sqrt{y+h(1+y)}, &p>0.
 \end{cases}
\]
After squaring, multiplying by \(\Gamma/(1-z^2)\) and subtracting \(\Gamma y\), the first line is bounded by
\(5h(1+y)+6\sqrt{hy(1+y)}\).
For the second use \(\sqrt{y+h(1+y)}\le\sqrt y+\sqrt{h(1+y)}\) in the cross term only. The bound is \(9h(1+y)+4\sqrt{hy(1+y)}\). These estimates use \(0\le\Gamma\le1\) and \(a_0\le2\). For losses use the signed current analysis with \(\mathcal T=1/(1+M)\le h\).

For \(K<0\), necessarily \(p<0\). Set \(z=r e^X<1\). The incoming power is still \(R_{\rm refl} y\) and the amplitudes have sizes \(\sqrt{(1+x)n}\) and \(r\sqrt{x(1+n)}\), with \(x=(e^{2|X|}-1)^{-1}\). Now \(r^2(1-e^{2X})/(1-z^2)=a_0\) and \(|\Gamma|/(1-z^2)=h\). The first quadratic bound applies. Thus \(|\Gamma|(1+n+y)\le h(3+9y)\). Using \(2\sqrt{y(1+y)}=1/\sinh|Y|\) and \(2|p|y\le\kappa/\pi\) proves (5). All bounds are on punctured cells and extend by limits where indicated.

### 4.2 Obtaining a finite-frequency comparison

For \(w\in[w_0,w_1]\), use
\[
 \beta^2=(\ell+1/2)^2-8-4aw_1-(15+a^2)w_1^2/2.
\]
If \(\beta>5/2\) and \(4\beta>d w_1\), the Whittaker comparison of the signed current analysis gives
\[
 \log M\ge \log P(\beta) + (2\pi/d-d) w-\pi am/d+
              2\beta[\log(4\beta/(dw))-1],
\quad
 P(\beta)=\sqrt{1-4/\beta^2}\frac{(2\beta-3)(2\beta-1)}{(2\beta+3)(2\beta+1)} .
\]
The expression has its minimum at \(2\beta/(2\pi/d-d)\) clipped to the panel. This handles an endpoint at zero by a limit. The functions `vertlog` and `vertcharge` in [b.inc](src/b.inc) use (5), the minimum distance to \(p=0\) for the decreasing factor and the angular ceiling. Cells with a failed test are evaluated by other methods. Each retained cost includes its physical width.

For small degrees the panel \((0,W]\) needs a distinct comparison. In the signed current analysis's vertical variable \(r=1+id\sinh v\) set \(z=dw e^v/2\), \(S_v=\mathrm{sech}\,v\), \(H_v=\tanh v\) and \(\sigma=(2w-am)/d\). The real potentials for the two spin signs satisfy
\[
 \Re P_{\pm}\ge e+z^2\pm4z+(\sigma^2-15/4)S_v^2\pm4\sigma S_vH_v,
\quad e=(\ell+1/2)^2-4aW-(aW)^2-8W^2-2dW.
\]
The coarse test uses the value at degree two. The last two terms are at least \(-4\) by completing a square. Thus for \(z\le1/4\) the potential exceeds 1 by the first check in `tiny`. For \(z\ge1/4\), \(v\ge v_0=\log(1/(2dW))\), the second check gives \(\Re P_\pm>5+z^2\pm4z\ge1\). On \(z\ge2\) use the comparison functions
\[
 e^{-z}(z+2)^{-5/2},\qquad e^{-z}z^{3/2}.
\]
Their second logarithmic-coordinate derivatives divided by the functions are at most \(z^2+4z+5\) and \(z^2-4z+5\), respectively. Their normalizations at infinity are those of the signed current analysis. At \(z=2\) both inward slopes are positive. Constant-potential comparison with 1 down to \(v_0\) has length at least \(\log 8\). Consequently the values and inward derivatives there are at least four and three times the respective starting values. The code propagates these componentwise bounds with positive transfer matrices on 200 panels. Endpoint values \(V_\pm\) and inward derivatives \(P_\pm^*\) give
\[
 M\ge e^{\pi\sigma}(V_+P_-^*+V_-P_+^*)/2 .
\]
This uses absolute value convexity for each normalized recessive solution and the Wronskian at \(v=0\), as in the signed current analysis. No lower bound is extrapolated from the smallest nonzero frequency node.

## 5. Infinite frequency and degree cover

For \(u=1/w, e=E/w^2\) scale the signed current analysis's contour potential by \(w^2\), and write \(z=\cos(x-i h)\), \(s=(2-am u)/d\). Then
\[
 P=7-e-u^2/4+4d(1+iu)z+d^2z^2
 -\frac{(s+2-2iu)^2+u^2/4}{2(1-z)}
 -\frac{(s-2+2iu)^2+u^2/4}{2(1+z)}.
\]
Use a continuous positive piecewise linear real frame \(A\) at 80 mesh points. The bound on the trace is \(|\mathcal T|\le2e^G\), where
\[
 G/w=\int_0^{2\pi}\frac{\sqrt{(uA')^2+|A^2+P|^2}}{2A}\,dx.
\]
This is the Hermitian-part propagation argument of the signed current analysis. For the entire slab \([u_0,u_1]\), take the minimum \(e_0\) of \(\ell(\ell+1)u^2-4au-a^2\), a lower bound by min-max. For **any** higher energy \(e\) replace the interpolating frame by \(\sqrt{A^2+e-e_0}\). The complex sum in the numerator stays fixed, the derivative decreases in absolute value, and the denominator increases. The frame remains periodic and piecewise smooth. Hence one estimate covers all higher angular energies.

[b.inc](src/b.inc) bounds \(G/w-2\pi s\) at the endpoints by the signed current analysis mesh rule with slope \(uA'\). Interpolate the vector in the norm before taking its norm. The quadratic chord defect from \(u\) is at most
\[
 (u_1-u_0)^2\left[1/4+\frac{(2a/d)^2+17/4}{\cosh h-1}\right]/4.
\]
Indeed each numerator has a quadratic contribution bounded by \((2a/d)^2+4+1/4\). The scalar \(2\pi s\) is affine. The angle interpolation error uses the second derivative bounds on \(z,z^2,(1\mp z)^{-1}\) from the signed current analysis and endpoint minima of the frame. Binary64 chooses only the positive frame and contour height.

For \(w\ge W\) in these panels both \(X,Y>1\). The trace formula is
\[
 E_v=p\Gamma\frac{e^{-4\pi w}+e^{-2\pi\sigma}-\mathcal T}{4\sinh X\sinh Y}.
\]
Since \(X+Y=2\pi\sigma\) and \(0\le\Gamma\le1\), we obtain \(|E_v|\le8(w+2\Omega_-)e^{r w}\) with \(r\) the larger of the computed rate and the upper bound on \(-2\pi s\). The joint ceiling implies \(g\le13(\ell+w)^2\) by \(3\pi(\ell+w)^2+6(\ell+w)\) for \(\ell+w\ge2\). Bound a polynomial of degree \(j\) with nonnegative coefficients by its starting value times \(e^{j(w-W)/W}\). The resulting integral has denominator \(-r-j/W\), checked positive. In [integral.cpp](src/integral.cpp) the maximum rate on all 24 inverse-frequency slabs is used once. In [spins.cpp](src/spins.cpp) and the fine pass each slab uses its own starting frequency and rate, extended to infinity as an upper integral of its **majorant**. The actual row only has to meet that bound on the slab. This is especially helpful on the negative azimuth.

For \(\ell\ge24\), first take \(w\le\ell/4\), \(\beta=0.6\ell\). The comparison test at 24 persists by the increasing quadratic difference and \(P(\beta)>1/10\). Minimizing over all positive \(w\) gives
\[
 \log M\ge -\log 10-\pi am/d+\ell h_0,\qquad
 h_0=1.2\log[2(2\pi/d-d)/d].
\]
In (5) use \(M^{-1}\le M^{-1/2}\), \(\kappa<1\), \(2\Omega_-<3\) and \(g\le13(5\ell/4)^2\). After multiplication by width \(\ell/4\), the ratio is at most \((25/24)^4 e^{-h_0/2}\). The other part \(w\ge\ell/4\) has \(w\ge6\), at most \(4w\) degrees and \(\ell+w\le5w\). With \(w+2\Omega_-<3w\) this gives the prefactor \(31200 f w^4\) in the common contour bound. Row 24 includes both unbounded pieces. Earlier rows stop the compact calculation exactly where their high-frequency estimate begins.

## 6. The soft limit and the metric identification

At \(w=2\Omega_-\), use (1)–(3) with the limiting thermal value. [soft.cpp](src/soft.cpp) evaluates all degrees 2 through 20 and verifies a bound uniform in \(|p|\le1/100\). For \(\ell\ge21\) use \(\beta=0.9\ell\). The comparison test persists by the increasing quadratic difference. The checked inequalities imply \(M>16^{1.8\ell}/10\). Hence (5) and the angular bound give the summable majorant
\[
 13(\ell+3)^2\,64\sqrt{10}\,(16^{-0.9})^\ell.
\]
Its geometric sum from 21 is below \(3\times10^{-17}\) in unnormalized density units. This bound controls both signs. The continuous finite summands and uniform convergence give an actual limiting density \(\mathcal E(0)\). At the north pole the other azimuth has no support near zero shifted frequency.

Using the relative variance formula with \(P=Q_s/(8\pi G)\) after subtraction, the positive approximate identity of mass \(2\pi\) now gives
\[
 P(z)/z\to\mathcal E(0)/(\pi b).
\]
If the raw limit exists, the affine screen identity gives \(P''+\kappa P'\to4\kappa^2(C_{\rm opt}-C_{\rm raw})\). Exponential convolution of this scalar equation followed by Cesàro averaging forces the same slope to equal \(4\kappa(C_{\rm opt}-C_{\rm raw})\). Consequently
\[
 S=\mathcal E(0)/(4\pi b\kappa),\qquad C_{\rm raw}=C_{\rm opt}-S.
\]
This proof uses the stated screen conditions and does not infer a derivative limit from a variance asymptotic. Under the summability argument's uniform summability and continuity off the thresholds, dominated convergence gives continuity of the optical integral on the small spin bracket. For the soft series the vertical estimate just given persists uniformly there by the same adverse endpoints, or by the summability argument's common majorant taken to the frequency limit. Real mode stability keeps the exterior Wronskian nonzero at these ordinary frequencies. The intermediate value theorem applies to the difference.

## 7. A sufficient condition for the raw limit itself

The preceding slope proof assumes existence of the raw limit. There is also a direct argument in the smooth relative transport prescription, if one retains the estimates for the **drive** used in the stationary shear limit. We give the conditions explicitly so that an application can distinguish a statement about one contracted shear kernel from a statement about the joint transport.

Assume zero initial data for the relative transport, and the smooth matrix drive difference with bounded covariance, exponential approach \(O(e^{-\alpha\min(z,t)})\) to its stationary kernel, and decay for one time fixed. Assume the limiting drive has integrable spectral density and the stationary shear contraction has the density of §6 divided by \(8\pi^2 b\). Take a parallel frame with the exponentially decaying corrections to the two transport equations, including one derivative on the screen equation coefficient. These are assumptions about subtracted two-point forms. All differentiations below occur at finite times before taking a limit.

### A Dini estimate at the soft point

Put \(f=\mathcal E/(8\pi^2 b)\). For fixed spin near each tested point,
\[
                 \int_{|p|<\delta}|f(p)-f(0)|\,\frac{dp}{|p|}<\infty .
\]
Indeed on a fixed sufficiently short real interval around \(p=0\) the large-degree estimates in §4 give \(C e^{-c\ell}\) for each absolute summand. Its first frequency derivative is bounded by \(\exp(C_1\ell^2)\). Here is a deliberately crude justification of the latter estimate.

On a fixed complex neighborhood one can separate each large-degree angular branch by a circle of radius \(\ell\) about the spherical value as the perturbation is bounded. The eigenvalue and projection graph bound grow polynomially. For the finite remaining simple angular branches use a finite subcover of the real interval. Keep the disk radii small enough for the horizon denominators, angular isolation and the relative regular divisor in §3. The two Frobenius series then have bounds \(e^{O(\ell^2)}\) including their Euler derivatives. In detail the scaled recurrence after dividing by \(2n(n+2\mu-2)\) has lag sum bounded by \(1/2+C/n+C(1+\ell^2)/n^2\) for all sufficiently large \(n\), with the finitely many earlier divisors uniformly separated. The product of running maxima up to \(C_2(1+\ell)\) costs at most \(e^{O(\ell^2)}\) by \(\log(1+x)\le x\), and beyond there the sum is below \(3/4\) for large \(C_2\). The same argument applies to the initial exterior series at a sufficiently small fixed height. On the fixed interval up to a large constant height the first-order system has norm \(O(1+\ell^2)\), and the §2.2 bound from that height costs at most \(e^{O(\ell^2)}\). Thus the numerator and \(A_\infty\) separately, and their derivatives by Cauchy on smaller disks, have the stated growth. On the real interval \(K\) is uniformly positive and \(0<\Gamma\le1\), so (3) bounds \(|A_\infty|\) below independently of degree. Differentiate the quotient on the real axis.

For the Dini integral of each difference use the smaller of \(2C e^{-c\ell}\) and \(e^{C_1\ell^2}|p|\). Splitting where these meet costs \(O((1+\ell^2)e^{-c\ell})\). This is summable. Only \(m=2\) occurs near this point.

### Differentiating the screen covariance by the transport equations

Absorb the sign of the curvature source into \(Z\). In the \(k\) normalization of the screen prescription write
\[
 \sigma'=Z-(\kappa I+D_0)\sigma,\qquad H'=2\sigma+B_0 H,
 \qquad D_0,B_0,B_0'=O(e^{-\alpha z}).
\]
Here \(H\) denotes the screen perturbation. Use brackets normalized by \(8\pi G\). Write \(K(z,t)=\langle \sigma(z),\sigma(t)\rangle\) with the corresponding componentwise version for unequal frames. For \(j=0,1\) the matrix kernels satisfy
\[
 \partial_1^j K(z,t)=K_\infty^{(j)}(z-t)+O(e^{-\alpha' t})\quad(z\ge t),
 \qquad \partial_1^j K(z,t)\to0\quad(z\to\infty,\ t\text{ fixed}).
\]
For \(j=0\) this is the stationary shear limit. For \(j=1\) use the first transport equation. The mixed kernel \(\langle Z(z),\sigma(t)\rangle\) requires just one integration against the damped shear propagator. For lags up to \(t/2\), the drive error and the difference from the constant-coefficient propagator are exponentially small in \(t\), with an integrable lag majorant. Larger lags and the omitted stationary propagation from negative times are exponentially damped. For fixed \(t\) apply dominated convergence on its finite history. In the stationary problem the mixed kernel minus \(\kappa K_\infty\) gives \(K_\infty'\) by differentiating the exponential convolution. Both stationary kernels tend to zero at large lag by the integrable spectrum. This uses no frequency derivative of the random drive.

For \(P=\langle H,H\rangle\) the integral representation of \(H\) has transfer \(I+O(e^{-\alpha t})\) from \(t\) to \(z\). Terms with \(B_0(z),B_0'(z)\) multiply at most polynomial growth. Differentiating the two finite-time slots using their equations therefore gives
\[
 \begin{split}
 P'(z)&=8\int_0^z K_\infty(z-t)\,dt+o(1),\\
 P''(z)&=8K_\infty(0)+8\int_0^z K_\infty'(z-t)\,dt+o(1)=o(1).
 \end{split}
\]
Indeed the error integrands, extended by zero to \(t>z\), have an integrable exponential bound in \(t\) and converge to zero at fixed \(t\). No derivative of the first displayed remainder was taken. The contraction is understood on the right sides.

The first integral equals \(\int f(p)\sin(pz)/p\,dp\), tending to \(\pi f(0)\) by the Dini estimate, the Dirichlet integral and Riemann–Lebesgue. Hence \(P'\to\mathcal E(0)/(\pi b)\). With the affine screen identity this proves existence and the claimed equality for that relative transport under the additional joint estimates. The extension to nonzero initial data needs these same fixed-early limits for the correlations of the initial screen with the late shear and its first derivative. This argument supplies no construction of an IRG metric Wick product.
