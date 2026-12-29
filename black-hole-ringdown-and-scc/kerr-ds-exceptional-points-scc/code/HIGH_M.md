# A fixed-background high-frequency upper bound

Here is a proposed analytic proof of the all-sector inequality. This part is a mathematical argument for review, independent of the finite Arb certificates. It needs no uniform error estimate as the geometry approaches extremality. The method is motivated by the photon-orbit calculation of [Dias, Eperon, Reall and Santos](https://arxiv.org/abs/1801.09694) and barrier-top quantization (compare [Dyatlov](https://arxiv.org/abs/1101.1260)). No extension of a slow-rotation theorem is assumed.

**Claim.** With the conventions of the accompanying manuscript, for each fixed uncharged four-simple-root geometry with a positive rotation parameter, and every fixed finite scalar mass, the infimum in the question is strictly below one half. It suffices to construct one sequence. No assertion about nonlinear evolution, interior transmission, stability of every mode or which mode realizes the gap is required.

## Orbit and algebra

Write \(D=\Delta_r, h=\Lambda/3, B=(1-u^2)(1+ha^2u^2), X=1+ha^2\). Maximize
\((a+\sqrt D)/r^2\) on the exterior interval. The maximum \(k\) is interior at some \(p\) by the square-root behavior. Put
\[
 \Omega=Xk/(1+ak),\quad J=X-a\Omega>0,\quad w=kp^2-a=\sqrt{D(p)}>0 .
\]
The polynomial \((kr^2-a)^2-D\) has zeros at zero and doubly at p. The absent cubic fixes the remaining root, so
\[
 (kr^2-a)^2-D=(k^2+h)r(r-p)^2(r+2p),\qquad M=(k^2+h)p^3 .
\]
This proves uniqueness and nondegeneracy. Both horizon values of \(kr^2-a\) are positive in the exterior closure at the endpoints since \(k>a/r_+^2\). At \(r=\sqrt{a/k}<r_+\) the identity gives \(D<0\), hence this radius exceeds the inner horizon.

Define
\[
 \lambda=\frac{w\sqrt{3M/p}}{p^2+a^2+aw}.
\]
We show \(\lambda<\kappa_-\). Let \(t=r_-/p\in(0,1), S=\sqrt{t(t+2)}, g=\sqrt{M/p}, K=kp/g<1\). Evaluating the identity and its derivative at the inner horizon gives
\[
 a/(pg)=Kt^2+(1-t)S,\quad w/(pg)=(1-t)[K(1+t)-S],
\]
\[
 \kappa_-=\frac{g^2p(1-t)}{r_-^2+a^2}\,[2KtS-2t^2-2t+1].
\]
The ratio of the square bracket in the last expression to \(K(1+t)-S>0\) decreases with K (derivative numerator \(t-1\)). At K=1 it is \(1-t+S\). Also \(a<r_+<p\) by \(D'(r_+)=r_+-a^2/r_+-h r_+(3r_+^2+a^2)>0\). Thus
\[
 \kappa_-/\lambda >
 \frac{2(1-t+S)}{\sqrt3(1+t^2)} > 1 .
\]
Indeed \(S\ge\sqrt3 t\) and the difference after clearing denominators is bounded below by \((1-t)(2-\sqrt3+\sqrt3 t)>0\).

## Angular ground state

Let \(\epsilon=1/m\) with positive integer m tending to infinity, \(\omega=m\Omega+z\) with z in any fixed bounded complex disk. The scaled angular eigenvalue \(E=\epsilon^2 L\) is for the regular (Friedrichs at real z) operator
\[
 -\epsilon^2\partial_u B\partial_u+
 \frac{(X-a(\Omega+\epsilon z)(1-u^2))^2}{B}
 +\epsilon^2\mu^2 a^2u^2 .
\]
At z=0 its leading potential has a unique minimum \(J^2\) and quadratic coefficient
\(C=2Ja\Omega+(1-ha^2)J^2>0\), since \(ha^2<1\). Indeed the positive event derivative above gives \(ha^2<1\). The excess is
\[
 \frac{Cu^2+((a\Omega)^2+ha^2J^2)u^4}{B}\ge Cu^2
\]
since \(0<B\le1\).

For clarity, subtract \(J^2\) and divide by \(\epsilon\). The first two eigenvalues at z=0 converge to \(\sqrt C,3\sqrt C\). Indeed after the unitary dilation \(u=\sqrt\epsilon\,v\), compactly supported tests converge in form to the harmonic oscillator. Cutoffs of its first two eigenfunctions give the min-max upper bounds. Normalized low eigenfunctions are tight by the uniform second moment bound, and bounded in local \(H^1\) since B tends to 1 locally. A subsequence converges strongly in \(L^2\) by compact embedding on each finite interval and the tail bound. The weak equation on compact tests gives oscillator eigenfunctions and orthogonality survives. This gives both lower bounds. For each fixed epsilon the same compactness near the original endpoints follows from the divergent potential. Regularity selects the regular Frobenius solution there.

For bounded complex z the change in this shifted operator is \(-2aJz\) plus a multiplication operator bounded by \(C_1(u^2+\epsilon)\), by cancellation of \(1-u^2\). Sandwich this remainder by inverse square roots of the positive shifted z=0 operator plus identity. Its norm is \(O(\epsilon)\) by the potential bound. On a fixed small circle around the ground eigenvalue translated by \(-2aJz\), the conjugated unperturbed inverse is uniformly bounded by the spectral theorem. A Neumann series and the rank-one contour projection thus give a simple holomorphic branch, uniformly
\[
 E=J^2+\epsilon(\sqrt C-2aJz+o(1)).
\]
Equivalently, one can take arbitrarily small fixed circles for the little-oh estimate. The bounded perturbation leaves the endpoint domain unchanged.

## Exact complex deformation of the radial equation

Use \(dx/dr=1/D\), choosing x=0 at p (x here is a tortoise coordinate). Multiplying by D gives
\[
 \epsilon^2 R_{xx}+(V+\epsilon W_\epsilon)R=0,\qquad
 V=J^2[(kr^2-a)^2-D],
\]
\[
 W_\epsilon=2J(kr^2-a)(r^2+a^2)z+\epsilon(r^2+a^2)^2z^2
 -D[(E-J^2)/\epsilon+\epsilon\mu^2r^2].
\]
Use the signed square root of V increasing through zero there. Define a real increasing coordinate q by
\(q^2/2=\int_0^x\sqrt V\,dx\) with sign q equal to sign x. It is analytic across zero and covers the real line. Write \(P=dx/dq\), so \(P^2 V=q^2\) and
\[
 P(0)^2=1/(JD(p)\sqrt{3M/p}).
\]
Substitution \(R=P^{1/2}U\) gives
\[
 \epsilon^2 U''+[q^2+\epsilon P^2 W_\epsilon+
 \epsilon^2 (P''/(2P)-3(P'/P)^2/4)]U=0 .
\]

Here the complex rotation can be made globally by a fixed small positive angle. On compact real segments this follows from analytic inversion and nonvanishing P. At each end \(q^2/2=-c_i\log d_i+H_i(d_i)\), with \(d_i\) the inward distance from the horizon, \(c_i=\sqrt{V(r_i)}/|D'(r_i)|>0\) using the positive root, and H analytic. Analytic inversion expresses \(d_i\) as a convergent series with nonzero linear term in \(\exp(-q^2/(2c_i))\). This gives uniform sectors around both rays for angles strictly less than \(\pi/4\) at large radius. There P is asymptotic to a nonzero constant times q with exponentially small relative error and differentiable asymptotics. Consequently the last parenthesis is bounded, and \(P^2 W_\epsilon=O(1+|q|^2)\) uniformly. Branches continue from the real interval.

At either end the outgoing solution in the scattering sense (ingoing at the event horizon) has exponent
\(-i[(r_i^2+a^2)\omega-amX]/|D'(r_i)|\) in \(d_i\). The other exponent has opposite sign. They are nonresonant for large m. On \(q=e^{i\theta}\sqrt\epsilon\,y\) with real y and small fixed \(0<\theta<\pi/4\), the outgoing exponential behaves as
\(\exp(i e^{2i\theta} y^2(1+O(\epsilon))/2)\)
up to a constant and algebraic factors, by the logarithm above. It decays at both ends, while the other solution grows. Analytic continuation on the log cover uses the continued logarithm. Thus a square-integrable solution on this contour gives exactly a two-horizon QNM, without replacing either boundary by a finite absorbing condition.

## Existence of zeros

After rescaling, the operator from the last equation is
\[
 T_\theta-e^{2i\theta}P(0)^2 W_0(p,z)+o(1),\qquad
 T_\theta=-\partial_y^2-e^{4i\theta}y^2 .
\]
The error is holomorphic and tends to zero in operator norm from the form space \(\mathcal V=\{v\in H^1(\mathbb R):yv\in L^2\}\) to its dual. Indeed divide the multiplier error by \(1+y^2\). On compact y-sets use local convergence, and for \(|y|>A\) the bound is \(O(A^{-2}+\epsilon)\).

Set \(d=-i e^{2i\theta}\), so \(\Re d>0\). The oscillator has compact resolvent by the compact form embedding and coercivity after multiplying its form by \(1/d\) (both kinetic and quadratic terms have positive real part, controlling also the L2 norm). Thus the shifted form pencil is Fredholm of index zero. The Gaussian \(e^{-dy^2/2}\) gives eigenvalue d. The kernel is one-dimensional by the constant Wronskian of two solutions in the form space, which must vanish by integrability. Its pairing with the conjugate adjoint Gaussian is \(\sqrt{\pi/d}\ne0\), excluding a Jordan chain.

Now \(W_0(p,z)=2Jw(p^2+a^2+aw)z-D(p)\sqrt C\). The limiting pencil has a simple zero at
\[
 z_* = \frac{D(p)\sqrt C-i/P(0)^2}{2Jw(p^2+a^2+aw)} .
\]
For explicit justification, split off the Gaussian in the domain and project the range against the adjoint Gaussian. The complementary block at this zero is invertible by Fredholm theory. It remains so in a small disk and under the norm-small perturbation. The scalar Schur complement converges uniformly there and its limiting derivative is nonzero by the pairing and nonzero slope above. Rouché on arbitrarily small fixed circles gives zeros \(z_\epsilon\to z_*\). Weak solutions are classical by the smooth ODE, and the contour argument gives outgoing solutions of the original radial equation.

Consequently \(-\operatorname{Im}\omega\to\lambda/2<\kappa_-/2\). For each fixed geometry and mass, sufficiently high positive m gives a witness. Taking the infimum over this and all other sectors can only decrease the ratio. This result is pointwise in parameters, with no numerical cutoff in m and no claim at coincident horizons.
