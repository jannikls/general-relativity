# The price of a remote real cut

## Statement and normalization

Put \(z=p_E^2/k_*^2,\ d=p_E^2G(p_E^2),\ c=\Lambda_g/k_*,\ L=c^2,\ H=\pi/2\). The pole residue is one. Throughout this file
\[
 d(z)=1+\int_L^\infty {z\over s+z}\,d\mu(s),\qquad \mu=P-N
\]
is an unsubtracted representation with finite real signed measure, no other terms. Write \(W=N([L,\infty))\) for the Jordan negative mass. From the UV limit, \(\mu(1)=-1,\ \|\mu\|=2W-1\), where \(\mu(1)\) means integration of the constant one.

Let \(W_c\) be the minimum of W under \(0\le d(z)\le1/z\) for \(z\ge1\). The same asymptotic holds if the band is required at every positive z. The following asymptotic is proved analytically.

\[
 \boxed{\displaystyle W_c=(1+o(1))\,{e^{\pi c}\over 8\pi e\,c^2}.}
\]

Consequently the expression \(W_c\ge C_0 e^{\pi c}\) with a fixed positive \(C_0\) is **false**. Every smaller exponent holds eventually. The algebraic factor matters. The proof below gives asymptotically matching spectral densities. [PROOF.md](PROOF.md) gives an exact finite-gap primal and dual limit construction. Neither the finite-gap optimizer nor the prefactor follows from fitting the source LP.

## Preliminary estimates

1. **Sum rule and slope.** Dominated convergence gives the sum rule. Locally, differentiation under the integral is justified by \(0\le zs/(z+s)^2\le1/4\), uniformly on compact positive z intervals after dividing by z. With \(\eta=2zd'/d\), \(d>0,\eta<0\), this gives \(2|\eta|d=-4zd'\le W\), sharp at \(s=z\) for a single negative pole. For two points \(y<z\), maximize the difference of the kernels at \(s=\sqrt{yz}\). A sign of a smear need not locate the support without a mass budget.
2. **One-sided price.** Dropping P and optimizing the threshold bound gives \((L+1)^2/(4L)\) for \(L>1\). This is the exact infimum in the one-sided problem. See [the extensions](GENERAL_GAMMA_AND_LEE_WICK.md).
3. **Half-plane estimate.** Assume \(|d(z)|\le z^{-\gamma}\) for \(z\ge1\), with \(\gamma>0\). On \(\Re z\ge-L/2\), the kernel has modulus at most one. On the half-plane cut at \([1,\infty)\) lift by \(z=(1+L/2)\sin(\pi u/2)-L/2\), \(0<\Re u<1\). The origin has \(a=\pi u_0=2\arcsin(L/(L+2))\). The right-edge Poisson density is \(p(y)=\sin a/[2(\cosh\pi y+\cos a)]\), left mass \(\omega=1-a/\pi\). Thus \(\log(2W)\ge\gamma I/\omega\), \(I=\int_\mathbb R p(y)\log[(1+L/2)\cosh(\pi y/2)-L/2]\,dy\). Apply the strip majorant to log modulus, truncating boundary data from below and then taking limits. For \(\delta=\pi-a\sim4/c\) put \(y=\delta v/\pi\). The scaled density tends to \(1/[\pi(1+v^2)]\), the log to \(\log(1+v^2)\). On \(|y|\le1\) dominate by a constant times \(\log(1+C v^2)/(1+v^2)\), and outside by an integrated \(O(\delta(1+\log L))\). Thus \(I\to\log4,\ I/(c\omega)\to\pi\log2/2\). This estimate alone does not give π.
4. **Upper cut.** Set \(z=L\sinh^2 w,\ h(w)=1-2zd(z)\). The source uses \(h=\cos(2cw)\). Its evenness removes the square-root ambiguity at zero. On the upper lip \(w=t+iH,\ s=L\cosh^2 t,\ t>0\). The signed density is \(-\sinh(\pi c)\sin(2ct)/(2\pi s^2)\). Cauchy's formula on the slit plane applies to \(d(z)/z\) after accounting for the unit pole. The endpoint is bounded and the large circle vanishes. The source upper bound follows by \(|\sin|\le1\). Its actual scaled W tends to \(1/(4\pi^2)\) by averaging, strictly above the optimum.
5. **Strip lower bound.** The even lift is analytic for \(|\Im w|<H\). For any smaller closed strip, \(s+z=L\cosh(w+t)\cosh(w-t)\) for \(s=L\cosh^2 t\). Use \(|\cosh(x+iy)|\ge\cos y\cosh x\) there. This yields the claimed uniform kernel bound, including at the threshold. On the full real band \(|h|\le1,\ h''(0)=-4c^2\). The source's interpolation of \(2|\Re w|\) needs care at its corner. On \(0<y<H'<H\), integrate the upper-edge bound \(\log(C_{H'} L(1+W))+2|x|\) against the strip Poisson kernel. Its mass is \(y/H'\) and absolute first moment is \(O_{H'}(y)\) by the explicit kernel. Truncation on long rectangles is justified by linear log growth and exponentially small end harmonic measure. This repairs that step.
6. **Limit.** If \(\log W/c\to r<\infty\), the rescaled \(h(x/c)\) form a normal family. A subsequential limit has modulus at most \(\exp(r|\Im x|/H')\), is bounded by one on the real axis, and has second derivative −4. Bernstein's entire-function derivative inequality twice gives \(4\le(r/H')^2\). Let \(H'\uparrow H\). Apply this to near minimizers, with a diverging liminf trivial. This proof assumes the full band. The proof below and the rational dual both permit the UV-only band. The linear program in the earlier note constrains a finite grid and cannot establish the coefficient.

## A sharper strip argument

The following details are important for the constant. The strip is the full horizontal lift, including negative real parts. Write \(d\sigma(t)=\tfrac12\operatorname{sech}^2t\,dt\) on the real line. Take an even real trigonometric polynomial \(v(t)=v_0+\sum v_k\cos(\lambda_k t)\), positive frequencies, with \(\int v\,d\sigma=0\). Define
\[
 \psi(w)=v_0 w/H+\sum_k v_k{\sin(\lambda_k w)\over\sinh(\lambda_k H)}.
\]
It is odd, real on the axis, \(\Im\psi(t+iH)=v(t)\) and \(\psi'(0)=0\). Indeed \(\int\cos(\lambda t)d\sigma=H\lambda/\sinh(H\lambda)\), by shifting the Fourier integral by \(i\pi\) past the double pole at \(iH\) (or the beta integral with \(u=(1+\tanh t)/2\)). On each fixed strip the derivative and imaginary part are bounded.

Two approximation facts will be used with the phase fixed before \(c\to\infty\).

* For \(\delta>0,\ R>H+1\) use the even multiplier
\[
 A(w)={w^2+H^2\over w^2+(H+\delta)^2}
       \left({R^2\over R^2+w^2}\right)^2 .
\]
It is positive on the real axis, vanishes at \(iH\), and decays as \(|\Re w|^{-4}\). On the top line the first quotient has modulus at most one by factoring into linear factors. Thus
\(\int\log|A(t+iH)/\tanh t|\,d\sigma\le1+o_R(1)\)
since \(\int_0^1-\log u\,du=1\). The quotient at zero has a finite nonzero limit in modulus. The log is continuous after filling in zero and tends to minus infinity at both ends. Majorize it by an even periodic continuous function with mean under σ at most an arbitrarily small amount higher. For example clip below at \(-B\), keep it through a long interval whose ends lie in the clipped region, then repeat. Take B large first. Uniform trigonometric approximation, an upward shift by the error and subtraction of the σ-mean give a v as above with
\[
 \sup_t |A(t+iH)/\tanh t|\, e^{-v(t)}\le e^{1+o_R(1)+\epsilon}.
\]
* For the upper construction one can instead achieve
\[
 \int_0^\infty \tanh t\,\operatorname{sech}^2t\,e^{v(t)}dt\le e^{-1}+\epsilon .
\]
Clip \(-\log|\tanh t|\) above at B, periodically extend from a large symmetric interval, approximate uniformly and subtract the σ-mean. First take the interval large at fixed B, then B large. Dominated convergence on the initial interval follows after multiplying by \(\tanh t\). This is also the Jensen minimum in the limit.

### Lower constant

Let \(\phi=2cw+\psi(w)\), and integrate
\[
 {A(w)[h(w)-\cos\phi(w)]\over \sinh^2 w\,\sin\phi(w)}
\]
around \(|\Im w|\le y_0\) with \(0<y_0<H\). For large c, \(\Re\phi'>0\) on a slightly wider strip than H, so the zeros of \(\sin\phi\) there are simple and real. Indeed \(\partial_y\Im\phi=\Re\phi^{\prime}>0\) and the imaginary part vanishes on the axis. At zero the numerator difference vanishes to order four. Elsewhere the residues are nonpositive since at \(\phi=j\pi\) the sign of the denominator derivative is \((-1)^j\). The first positive node satisfies \(L\sinh^2 w\to\pi^2/4>1\). Thus the UV band suffices. Vertical ends tend to zero along \(\phi(X)=(n+1/2)\pi\) and its negative, using the bounded phase correction derivative, exponential sine growth away from the axis, and A's decay. The bottom runs to the right, the top to the left. By reflection the imaginary part of the integral from left to right on the top is nonnegative.

Write \(J(f)\) for the top integral with numerator \(A f\). Hence \(\Im J(h)\ge\Im J(\cos\phi)\). Move the latter line to H. Uniformly there \(\cot\phi=-i+O_v(e^{-2\pi c})\). Thus
\[
 \Im J(\cos\phi)=\Re\int_\mathbb R A(t+iH)\operatorname{sech}^2t\,dt+o(1)=:B_A+o(1).
\]
Here \(B_A\to2\) by dominated convergence as \(\delta\downarrow0,R\uparrow\infty\).

For \(J(h)\), **move the line separately for each kernel**, never through an assumed analytic continuation of an unknown measure. Split \(h=1-2z-2\int z^2/(s+z)\,d\mu\). Move to \(H+\eta\) below the poles of A, with \(0<\eta<\min(\delta,H,R-H)\). Both old and new lines have uniform kernel bounds by the cosh factorization. The new integral is \(O_{A,v,\eta}(L(1+\|\mu\|)e^{-\pi c-2c\eta})\). Only the two kernel poles at \(w=\pm t+iH\) intervene. Each residue for unit mass has modulus
\[
 {L |A(\pm t+iH)|\over |\tanh t|\,|\sin\phi(\pm t+iH)|}
 \le (2+o(1))L e^{-\pi c}e^{1+o_R(1)+\epsilon}.
\]
This follows from \(|z'|=2s|\tanh t|\) and \(|\sinh^2 w|=s/L\). At \(s=L\) the combined residue follows by continuity of the two line integrals, including an endpoint atom. Fubini holds on the lines by absolute integrability. The residue estimate is uniform since \(|\sin(x+iY)|\ge\sinh Y\) with \(Y=\pi c+v(t)\) and bounded v. The two line integrals are continuous as \(s\downarrow L\) by the same uniform bounds. Counting \(2\pi\) per residue gives
\[
 B_A+o(1)\le (8\pi e^{1+o_R(1)+\epsilon}+o(1))\,L e^{-\pi c}\|\mu\|+o(1).
\]
Take the liminf first, then remove the auxiliary errors. Since \(W=(1+\|\mu\|)/2\), the lower coefficient is \(1/(8\pi e)\).

### Matching upper densities

A single sinusoid has too large a mean absolute value. Choose a finite odd sine polynomial
\(S(u)=\sin u+\sum_{m=2}^M b_m\sin(mu)\)
with mean \(\langle|S|\rangle\le1/2+\epsilon\), where angle brackets denote period average. Indeed use \(\sin^{2n+1}u\) divided by \(2\langle \sin^{2n+2}u\rangle\). The ratio tends to \(1/2\) by concentration at the two maxima of absolute sine. Conversely the first sine coefficient forces at least \(1/2\).

Fix v from the upper approximation. Put \(\xi=e^{-\pi c/2},\ k=\sqrt{(4c^2-2\xi)/(1-\xi)},\ \Phi=kw+\psi,\ Q=(1-e^{-w^2})^2\). In particular \(k-2c=o(1)\). For each m choose \(P_m(w)=\sum_\ell a_\ell e^{i\omega_\ell w}\) with real coefficients and real frequencies so that on \(w=t+iH\)
\[
 \int_0^\infty \tanh t\,\operatorname{sech}^2t\,
 e^{m v(t)}\,|Q(w)P_m(w)-b_m e^{-(m-1)v(t)}|\,dt<\epsilon/M .
\]
To see existence, divide the desired boundary values by Q, which has no zero on that line (a zero would require \(t=\pm H,\ 2H^2\in2\pi\mathbb Z\)). The quotient is bounded and satisfies reflection by complex conjugation at \(-t\). Truncate with an even continuous cutoff, periodically extend with a long period, and take Fejér means. The reflected symmetry makes the Fourier coefficients real. Compensate each mode by \(e^{\omega_\ell H}\) on lifting to w. Tail control uses the uniform bound on the boundary polynomials. Interior constants may be large but are fixed before c increases.

Use the even real lift
\[
 h_c=(1-\xi)\cos\Phi+\xi e^{-w^2}+
 {Q\over2}\sum_{m=2}^M e^{-(m-1)kH}
 \left(P_m(w)e^{-im\Phi(w)}+P_m(-w)e^{im\Phi(w)}\right).
\]
It satisfies \(h_c(0)=1,\ h_c''(0)=-4c^2\). On the real line the first two terms leave slack at least \(\xi(1-e^{-w^2})\) on both sides. The correction is \(O(e^{-kH})(1-e^{-w^2})^2\), so the entire real band holds for large c. Define \(d=(1-h_c)/(2z)\). Evenness cancels the local root at zero. Inverting with \(w=\operatorname{arsinh}(\sqrt z/c)\) gives opposite values across the negative segment inside the gap, so the two analytic branches glue. The lift is analytic and bounded for each c on the closed strip, hence \(d/z\) has only the required pole and cut and decays as \(O(|z|^{-2})\). The matching measures are explicitly
\[
 d\mu_c(s)={\Im h_c(t+iH)\over 2\pi s^2}\,ds,\qquad
 \|\mu_c\|={1\over\pi L}\int_0^\infty \tanh t\,\operatorname{sech}^2t\,|\Im h_c(t+iH)|\,dt .
\]
These formulas follow by the same slit contour as for the source witness. The sign of the upper lip is fixed by \(\Im(d/z)=-\pi\,d\mu/ds\).

On the top line, \(-2e^{-kH}\Im h_c\) differs from \(e^v S(kt+\Re\psi(t+iH))\) in the indicated weighted \(L^1\) norm by at most \(\epsilon+o(1)\). The growing exponential supplies this term and the reflected exponential is suppressed. Averaging the absolute value is legitimate by uniform Fourier approximation of \(|S|\) and the Riemann–Lebesgue lemma with the fixed phase absorbed in the integrable coefficients. Therefore
\[
 \limsup L e^{-\pi c} W_c
 \le { (1/2+\epsilon)(e^{-1}+\epsilon)+\epsilon\over4\pi}.
\]
Sending the errors to zero proves the match. A diagonal sequence gives asymptotically optimal measures. No equality at finite c for this family is asserted. The constant comes from a boundary weight and a first Fourier coefficient, both of which are lost in a pure exponential-type argument.
