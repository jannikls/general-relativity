# Arbitrarily large complete-line deficits on a fixed spherical metric

The point of this test is to separate the **state** problem from the **coupled** problem. Here a single Hadamard conformal scalar can exceed the required signed deficit on both the past half and the full achronal line, whatever the value of $GH_f^2>0$. The metric has a flat end of **zero** ADM mass and is prescribed. The state does not source it.

## Geometry and normalization

Use $H_f=1$ units. Use the smooth step $S_0$ of [CENTER.md](CENTER.md), and put
\[
 \tau(r)=\tfrac12\int_0^r S_0(y-4)dy,\quad
 w=\tau(r)-\eta,\quad
 u(w)=\int_0^w[1-S_0(2v-3/2)]dv .
\]
On $w>0$ prescribe $g=u^{-2}(-d\eta^2+dr^2+r^2d\Omega^2)$. This uses the first example of the reference focusing calculation. The step has $S_0(1-z)=1-S_0(z)$ by symmetry of its integrand. Thus $u=w$ up to $3/4$ and $u=1$ from $5/4$ on. The center is regular, the entire early past is flat and the spatial end at fixed finite $\eta$ is eventually exactly flat. For any future causal curve $-3/2\le dw/d\eta\le-1/2$ and spatial speed is at most one. A finite endpoint away from $w=0$ would have a spatial limit allowing continuation. Thus $w$ ranges from infinity to zero on inextendible curves and any $\eta<-5/4$ slice is a complete flat Cauchy slice. The domain is a past set in Minkowski space and is causally convex.

Consider the future inward ray
\[
 \eta<0,\qquad r=c-\eta,\quad c=1/2,\qquad
 k=C u^2(\partial_\eta-\partial_r).
\]
Here $C>0$ is constant. The conformal connection difference on the flat null tangent $l$ is $-2(lu)l/u$, giving this affine parametrization. The line is achronal by the flat light cones, avoids the center and has infinite affine length in each direction since $d\lambda=d\eta/(C u^2)$. On the whole line $u=u(-\eta)$: for $r>4$ both arguments are in the constant range. At $\eta=-1/2,r=1$ the area radius $R=r/u$ is two, $|\nabla R|^2=1-R^2=-3$, and $kR=C/2$. The unit future areal normal is $-\nabla R/\sqrt3$. Taking $C=2\sqrt3$ gives unit energy in this frame, exactly the target normalization. The future ray is in de Sitter and its Ricci integral vanishes.

## State construction

Use the pullback of the Minkowski vacuum with one factor of $u$ at each point, and shift the field by the real classical solution $M u f$ with adjustable real $M$. Indeed for $\Omega=1/u$, the conformal connection gives $R_{\rm scalar}=-6\Omega^{-3}\Box_{\rm flat}\Omega$ and
\[
 P_g(\Omega^{-1}f)=\Omega^{-3}\Box_{\rm flat}f .
\]
This follows by expanding $\Omega^{-4}\partial_a(\Omega^2\eta^{ab}\partial_b)$ in the wave operator. The positive type and commutator are preserved by real multiplication and the normal field normalization, with the conformal factors cancelling against the hypersurface measure and unit normal in the antisymmetric Cauchy pairing. The restriction to the past set uses the same retarded and advanced propagations between its points since no intervening causal arc leaves it. Locally the flat denominator times the two conformal factors of the metric has leading quadratic form $2\sigma$ and the same null cone. The smooth division, boundary-value and transport proof in [BOUNCE.md](BOUNCE.md) applies with $F=\Omega(x)\Omega(y)\sigma_{\rm flat}$, proving the Hadamard expansion. The shift is the algebra map adding a real solution times the identity, with inverse the opposite shift. It preserves positivity, the equation and the commutator, adding the smooth product $M^2 (u f)(x)(u f)(y)$ to the two-point function.

Along the line, prescribe
\[
 f_{\rm ray}(\eta)=p_T(\eta)+\epsilon h(\eta),\quad
 p_T=S_0((\eta+2T)/T),\quad T>2 .
\]
Take $h$ any smooth nonzero nonnegative bump in $(-7/10,-3/5)$, for example the rescaled unnormalized step density. This restriction is realized by a regular compact-data spherical wave. Extend $f_{\rm ray}$ smoothly past zero by one and cut it off by $\eta=1/4$. Set
\[
 F_1(v)=\frac{c-v}{2} f_{\rm ray}((c+v)/2),\qquad
 f(\eta,r)=\frac{F_1(\eta-r)-F_1(\eta+r)}r .
\]
The possible singularity is removable because the numerator is smooth odd in $r$, and $rf$ solves the one-dimensional wave equation. In fact the quotient is the negative integral of $F_1'$ along the segment in the variable $r$ with parameter from $-1$ to 1, hence smooth even and smooth as a radial function. The initial data have compact support at any fixed early time. Since $F_1(c)=0$, the restriction is exactly as prescribed.

## Full signed integral

The unshifted renormalized contribution is finite. It vanishes in the early vacuum. On the central time-dependent patch it is spatially homogeneous and isotropic, and the flat FLRW formula of HADAMARD.md has $D=0$ by continuity to the flat region. Here $\mathcal H=du/dw$ and $\dot{\mathcal H}=-u\,d^2u/dw^2$. Thus the unshifted null projection is nonpositive during the transition and zero afterwards. The calculation uses only local values of the specified two-point distribution, even where an extension of the patch to an entire homogeneous universe would fail.

On the line use primes for $\eta$ derivatives. The difference of renormalized stresses is exactly the polarized classical tensor of the shift by (2) in HADAMARD.md. For unit $M$, $R_{kk}=2C^2u^3u''$, and expansion of
\[
 [k(u f)]^2-\tfrac16 k^2[(uf)^2]+\tfrac16 R_{kk}(uf)^2
 = C^2 u^6\left[(f')^2-\tfrac16(f^2)''\right]
\]
shows cancellation of all derivatives of $u$. Put $W=u^4$ and let $I$ be the integral of this difference over either the full line or the portion ending at the cut. The two are equal since $f$ is constant on the ray following the bump. The initial rise lies entirely at $W=1$ and the bump lies at $W=\eta^4$ with $p_T=1$. Integrating by parts on each varying portion therefore gives exactly
\[
 I/C=\frac{1}{T}\int_0^1(S_0')^2
 -\frac{\epsilon}{3}\int 12\eta^2 h(\eta)d\eta
 +\epsilon^2\int\big(\eta^4(h')^2-2\eta^2h^2\big)d\eta .
\]
Write the three coefficients as $J/T-\epsilon B+\epsilon^2 A$. Choose $0<\epsilon<B/(2(1+|A|))$ and $T>\max(2,4J/(\epsilon B))$. Then $I/C<-\epsilon B/4<0$. Multiplying the shift by $M$ multiplies the difference by $M^2$. Hence the effective quantum deficit is unbounded above even for the full achronal line. This works at one species without changing curvature. No such inference follows for a minimal field from this argument, which uses the conformal improvement term.

**Explicit failure of self-consistency.** Take zero classical stress, or a separately specified source obeying NEC. On the early rise, inside the flat region, the integrated null projection of the shift is strictly positive and the vacuum projection is zero. But the geometric Ricci projection is identically zero there. This is inconsistent even with one null component of the coupled equations. In addition, the fixed end lacks the prescribed nonzero ADM mass. The calculation shows exactly why an unrestricted fixed-metric state search cannot deliver the desired exclusion or construction.
