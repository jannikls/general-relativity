# Refined spherical bounds

[sphere.cpp](../../numerics/sphere/sphere.cpp) and [bounds.hpp](../../numerics/sphere/bounds.hpp) use FLINT directly. The table is read to challenge its rounding and compare bounds. It supplies no radial solution or bound constant. The same formulas for the published endpoints were also evaluated separately. All numbers below include multiplicity where applicable.

* On the exterior the derivative of \(|\dot Z|^2+(\omega^2-U)|Z|^2\) is \(-\dot U|Z|^2\). In the forbidden region any real projection of \(\dot Z\) with an interior positive maximum would require a zero of the field projection. There its second derivative is positive. Project along the complex derivative at the candidate maximum. The second row of the transfer applied to the conserved imaginary product then bounds transmission by \(8\omega^2/[k_b^2\sinh^2(30 k_b)]\). The \(\omega^2\) is essential in the infrared. The program checks the turning regions in \(1/r\) and the barrier on \([5,10]\) with 1,536 cells each. Dependence of both tests on \(1/\lambda\) is affine. Comparison with constant \(k_b=.036n\) gives the initial field bound \(90\omega/n\). Here and below \(n=\sqrt{\ell(\ell+1)}\). These tests permit \(\sqrt{J_0}\le1.05\), \(|G(0)|\le1.25/\sqrt n\), including the correction for \(n\ge16\).
* To evaluate the Liouville error, let \(A_1=(\log P)'\), \(J=[f(A_1^2-4A_1')-4f'A_1]/16\), \(R=fJ/P\). The program differentiates these identities through \(R''\) using ordinary derivatives. The first cost density is \(|J|/\sqrt{|P|}\). The second, before the external \(1/(m^3\inf|g|)\), is bounded by
\[
 \frac{|JR|/4+|fR''+(f'-f A_1/2)R'|/3+|f(R')^2|/(3m^2)}{\sqrt{|P|}} .
\]
  This follows by rescaling twice and using \(|g|\ge3/4\). The last denominator in this independent computation uses \(m^2\ge256\) on corrected low paths and \(m^2\ge9\) on corrected high paths. Thus the costs below need not coincide with the baseline's looser unweighted costs.
* The real paths use 1,024 cells each and 10 or 28 subdivisions of the normalized ratio or high parameter. Near 1 expand in \(r=1+x+xz\), divide by \(x^3\) at the base point, and let \(t=\tilde q_0/\tilde P_0\in[0,1]\). The normalized derivatives of \(P\) are the corresponding derivatives of \(\tilde q\) times \(t/\tilde q_0\). The measure is \(dx/\sqrt x\). \(R\) brings one extra \(x\), and the last quadratic derivative term in the cost brings two. This includes the simultaneous \(x,\omega/n\to0\) corner. In the high region use monotonicity of \(t/(\epsilon^2+t q)\) and an independent reciprocal enclosure. The high radicand is bounded below. For fixed real \(r\), positivity of \(1+rf'/\lambda\) also follows from the low check up to 3 and the smooth bounded derivative on the remaining segment.
* On \(4+e^{-i\theta}\), 2,048 angular panels, four intervals in \(1/\lambda\) and eight in \((\omega/n)^2\) enclose \(L=(\zeta/f)^2P\), its angular derivative, and the residuals. On each half-arc, induction from its real endpoint uses either strictly positive imaginary part or inward positive derivative. Thus \(\Re\sqrt L\ge0\), with the branch fixed at \(r=3\). For the first cost the program also bounds the numerator \(16P^2 J\) by its frequency endpoints and the chord in \(1/\lambda\) plus the quadratic coefficient modulus divided by 16. The integrated attenuation in each weight uses only completed panels. There is no assumed monodromy at the cubic singular point.

The following common outer thresholds passed separately on both precisions.

| path | first integral | corrected numerator integral | \(\sup\lvert R\rvert\) | additional test |
|---|---:|---:|---:|---|
| arc | <1.05 | <76 | <1.5 | \(\sup\lvert DR\rvert<20,\ \int\Re\sqrt L>1.82\) |
| real low | <0.96 | <0.84 | <0.12 | includes endpoint |
| real high IE4 | <0.94 | <4.4 | <0.24 | \(m\ge3\) for correction |
| real high IE8 | <0.94 | <2.3 | <0.24 | same |

The weighted first costs are below .25, .027 and .012 at \(n\ge1,4,8\) respectively. The corrected weighted numerator cost is below .0059 at \(n\ge16\). The larger first arc bound here than in the baseline is offset by other improvements. For \(n<16\) put \(E=1.05/n,\ T=(.25,.027,.012)/n\) in those ranges, \(a_0=1.25/\sqrt n,\ d=e^{-1.82n}\). The low-amplitude bound used is
\[
 M=\frac{1.05+(1+d)a_0}{1-(E+T)/2},\quad
 L_n=(d a_0+TM/2)e^{.48/n}+1.05\sinh(.48/n).
\]
For \(n\ge16\), \(|g|\ge.997\) on the arc, the extra propagator costs at most \(e^{1.05/32}<1.04\), and \(E,T,e\le(77,.006,.85)/n^3\) in the notation of SPECTRUM (7). Substituting at 16 gives \(M<2,\ n^3G_b<.007,\ n^3L_n<.47\). The bounds decrease thereafter by monotonicity of \(n^{5/2}e^{-1.82n}\), \(e^{c/n^3}\) and \(\sinh z/z\) as \(z\downarrow0\). At \(m=40\omega\ge n\), \(\operatorname{atanh}(e^{-X})\le .1/m^3\) since \(X>3.3m\) and \(m\ge\sqrt2\). The same rapidity addition gives high-amplitude caps \(.55/m\) below 3 and \(H/m^3\) above, \(H=2.36,1.29\) respectively.

Integration against \(\omega\,d\omega\), with \(D=1/(12800\pi^2)\), \(s=\max(n,3)\), now gives
\[
 U_\ell^*=(2\ell+1)D[(nL_n)^2/2+.55^2\log(s/n)+H^2/(4s^4)] .
\]
Each of the 4,608 positive-degree bounds was smaller than its the baseline formula. The published \(\ell^{-3}\) tail test holds. A stronger summation uses the exact identity
\[
 (2\ell+1)/n^4=1/\ell^2-1/(\ell+1)^2 .
\]
Above \(N\ge15\) this gives \(D(.47^2/2+H^2/4)/(N+1)^2\) in \(vv\). With the old amplitude constants 1 and \(4.4,2.2\) the same identity alone gives affine tails below \(5.092\,10^{-10}\) and \(2.899\,10^{-10}\) above 2304. The tighter constants give the tails in the paper. The offline arithmetic independently collapses the entire improved block from 16 to infinity.

### Direct radial bands and monopole upper bound

On each step beginning at \(R\) the program uses \(U=R Z/r,\ W=r(\dot Z-fZ/r)/(\omega R)\). The diagonal terms disappear. In \(r\) the off-diagonal entries are \(\omega R^2/(r^2f)\) and \((\lambda/\omega-\omega r^2/f)/R^2\). Multiplication by \(r^2P_*\) clears both denominators. The two real columns start at the identity, representing \((1,i)\). A dyadic step \(h\) uses the complex radius \(2|h|\) and row-sum bound \(<5\) after multiplication by \(|h|\). Growth to the circle is at most \(e^{10}<23000\). Cauchy's estimate summed past order 100 costs \(23000\,2^{-100}\) times an initial norm. The program charges both real columns, both final scale factors and every discarded ball radius before restarting the center. The real-axis amplification uses
\[
 (a/b)\exp[\lambda(1/b-1/a)/(2\omega_-)]
\]
in the original normalized pair, since the free part is skew. The discarded event-end length costs the analogous factor minus one after a free phase adjustment. The determinant test detects large transport errors but supplies no error radius.

For the monopole the frequency change is cheaper **after rotation**. Fix \(s(2)=0\), remove the free rotation, and bound the difference of the rotated symmetric matrices by \(2\Delta |s|/r\). Endpoint rotations preserve the incident phase and reflected modulus. Fubini gives weights \(\log(r/b)\) on \([b,2]\) and \(\log(a/r)\) on \([2,a]\) against \(|1/f|\), where \(a,b\) here are the numerical start and finish. Replace the logs by \((r-b)/b,(4-r)/r\), respectively. The latter cancels the outer pole. The program uses 4,096 rectangles per part, ends at \(1+6/64\), then spends rapidity \(\log b\). For the dipole the program uses the exact finite tortoise difference plus the \(\lambda/\omega\) variation, ends at \(1+3/64\), and integrates the signed second residual in absolute value over 384 cells. In this calculation
\[
 \delta g^2 P/f=-JR/4-\{(fR')'-(P'/2P) fR'\}/(4g)+3f(R')^2/(16g^2)
\]
for \(m=1\). The remaining rapidity is half the integral after division by \(g\sqrt P\). Use lower modulus \(q\cosh z-\sqrt{1+q^2}\sinh z\) for rapidity cost \(z\). This verifies a reverse triangle bound for **every** exterior reflection phase.

| mode | frequency and half width | steps IE4 / IE8 | gap floors IE4 / IE8 | resulting \(vv\) band floors, rounded down |
|---|---|---|---|---|
| 0 | \(.02\pm.00005\) | 106 / 106 | .323 / .2257 | \(2.6426\,10^{-9}\) / \(1.2903\,10^{-9}\) |
| 1 | \(.1\pm10^{-16}\) | 297 / 308 | \(2.46\,10^{-6}\) / \(7.16\,10^{-7}\) | \(4.5986\,10^{-30}\) / \(3.8957\,10^{-31}\) |

The dipole band is ten times as wide as the baseline's. These replace overlapping the baseline bands. Only the disjoint the projection band \([2^{-14},2^{-13}]\) is added to the monopole. Its relative exterior error is \(<.580\) from integrating the zero-mode transfer against \(\log(r/4)/f\). The infinity sine kernel gives the transmission cap \(<.066\), and \(|B/A|\le15/17\) in the baseline convention gives gap \(>.09\). The leading normalization is \((2\ell+1)\omega_c\Delta d^2/(4\pi^2)\) for a symmetric band and gap \(d\).

For an upper bound the program repeats both integrations by parts in the projection (9), bounding \(w,\dot w\) and the variations on 3,072 cells. The resulting \(K_2\) is below .00159 and .00115 respectively. With \(M=17/8,\ S=15/8,\ t=\kappa_+^2/24\), the triangle inequality in \(L^2(\omega\,d\omega)\) gives
\[
 a_0\le [M\sqrt t+\sqrt{S^2 t+S K_2}]^2/(8\pi^2).
\]
Here \(\int\omega \min(S,K_2/\omega^2)^2d\omega=SK_2\). This tightens the projection without solving for the exterior phase.

| degree | IE4 \(vv\) upper | IE8 \(vv\) upper |
|---:|---:|---:|
| 0 | \(5.434\,10^{-5}\) | \(4.012\,10^{-5}\) |
| 1 | \(2.847\,10^{-5}\) | \(2.819\,10^{-5}\) |
| 2 | \(1.984\,10^{-5}\) | \(1.936\,10^{-5}\) |
| 16 | \(5.307\,10^{-9}\) | \(1.859\,10^{-9}\) |
| 2304 | \(1.945\,10^{-15}\) | \(6.811\,10^{-16}\) |

These are upper bounds on integrals. The sudden improvement at 16 reflects the change of method. The numerical lower bound for each \(\ell\ge2\) remains zero.
