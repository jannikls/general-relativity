# A local no-go from metric bounds and the commutator equation

For minimal massless fields, the point test can be applied without postulating numerical bounds on the commutator tail. Here is a sufficient **metric** regularity class and the resulting necessary scale loss. Constants in this argument are uniform within the stated class. They are not the illustrative numerical inputs to the Arb runs.

Use $H_f=1$ units, subtraction length one, $C=0$, and the past interval hypotheses for (2) of [DEFICIT.md](DEFICIT.md). Pick **any** point where $\mathcal R<-3/2$, which exists by that proof. Normalize a future timelike vector $l$ by $|k\cdot l|=1$ with the line's affine $k$. At that point suppose the following local control holds at length $\lambda\in(0,1]$ in Hubble units. This $\lambda$ denotes a neighborhood size, unrelated to an affine parameter.

* In coordinates measured in units of $\lambda$ the metric divided by $\lambda^2$ is $\tilde g=-dt^2+h_{ij}(t,z)dz^i dz^j$, with the point at $(0,0)$ and time axis tangent to the chosen observer. On $|t|<4d$, $|z|<4vd$ assume $v^{-2}I\le h\le v^2 I$ and uniform smooth bounds on $h$ and its partial derivatives. Here $d>0$, $v\ge1$ and the derivative bounds are fixed across candidates.
* The box lies inside a causally convex normal neighborhood, with the Hadamard expansion of [HADAMARD.md](HADAMARD.md) valid for pairs there. Use the local expansion definition on these neighborhoods. No **bound** on any state-dependent smooth remainder is assumed. The proof makes no claim that a normal neighborhood of any prescribed size exists solely from curvature invariants.

Then there is a constant $c_0>0$ depending only on those uniform controls such that
\[
 \boxed{\qquad Ng>c_0\,\lambda^8,\qquad g=GH_f^2 .\qquad}
\]
In particular a family with a common positive lower bound on this regularity scale at one such point per spacetime cannot achieve the cut for $Ng\to0$. This no-go applies to all Hadamard states in that class. It is local in time and independent of the future tail and the far-end mass.

## Uniform geometric coefficients

We may decrease $d$ by a common factor. On sufficiently short coordinate segments the joining geodesic and the inverse endpoint map are then uniformly smooth. To see the quantitative reason, integrate the geodesic equations $x'=p$, $p'=-\Gamma(x)pp$ over unit parameter, with $|p(0)|\le r$. The connection is uniformly bounded, hence $|p|\le2r$ for small $r$ by first exit. Variation of the integral equations gives $x(1)=x(0)+p(0)+O(r^2)$ and $\partial_{p(0)}x(1)=I+O(r)$, with uniform errors by the integrated linear inequality. Inverting for nearby endpoints is contractive after subtracting the identity, with derivative of the inverse bounded by two. Higher variations solve the same bounded linear system with sources made of lower variations and bounded derivatives of the connection. Integration and induction bound each fixed derivative. Work inside the original larger box, choosing the smaller one so the joining paths remain inside. This gives bounds for the world function, $U$ (its determinant denominator stays separated from zero), and all fixed-order coefficients and derivatives by the transport integrals. Parallel frames are bounded by the same linear ODE argument. The initial components of normalized $k$ are bounded by the metric comparability.

For clarity, under the constant scale change the normalized field kernel is $\widetilde W=\lambda^2 W$ in the scaled coordinates. The distance function scales by $\sigma_{\rm old}=\lambda^2\tilde\sigma$, $U$ is unchanged and $(v_i)_{\rm old}=\lambda^{-2i-2}\tilde v_i$ by transport. Thus the scaled logarithm is $\log(\lambda^2\tilde\sigma_+)$ with an extra **real** constant. All subsequent estimates on the imaginary part are independent of this constant.

## Estimating the tail without choosing a reference vacuum

Use the expansion through $j=12$ with the scaled metric and write $w=\Im\widetilde w_{12}(x,y)$ for the imaginary remainder inside the $8\pi^2$ convention. We need only $C^9$ regularity, obtained also by truncating a higher expansion since the first discarded power is 13. Put $x=(t,z)$. Causal support of the commutator and the real spacelike parametrix make $w=0$ at spacelike separation. In particular every joint derivative through order nine vanishes there and by continuity on the local light cone. In the timelike interior direct application of the field equation and transport identities gives
\[
 \widetilde\Box_x w=-\pi\,{\rm sgn}(t-y^0)\,
 {\bf1}_{\tilde\sigma<0}\,\tilde\sigma^{12}\,\widetilde\Box_x\tilde v_{12}.
 \tag{1}
\]
Indeed each inverse power and every non-logarithmic term is real away from the cone. The only remaining logarithmic coefficient after applying the operator is $\tilde\sigma^{12}\widetilde\Box_x\tilde v_{12}$. Equation (1) extends across the cone since the remainder is differentiable and the right side vanishes there to high order. Derivatives of the right side up to order seven are uniformly bounded. Each term still has a positive power of $\tilde\sigma$ at the cone, and the time sign changes within causal support only at the vertex. At $t=y^0$ the data for $w$ and all the needed derivatives are zero. This argument uses no smallness of the real part of $\widetilde w_{12}$.


Take $|y^0|\le d/2$, $|{\bf y}|\le vd/2$ and $|t|\le d$ in the reduced box. A causal separation in the normal neighborhood has a causal joining geodesic. This cone property follows by the first variation identity $\nabla\sigma=$ final tangent of the unit-parameter joining geodesic, so the null boundary has null normal with only its generator causal tangent. Timelike curves cannot exit the future cone after entering from the vertex, and the past argument is reversed. Causal convexity rules out exterior shortcuts. The short joining geodesics just constructed stay in the larger synchronous chart where coordinate causal speed is at most $v$. Thus the support in $z$ is inside $|z|\le 2vd$ and there is no spatial boundary term when integrating over $|z|<3vd$.

Here are explicit energy estimates establishing the needed uniformity. For $|\beta|\le2$, take $q=\partial_y^\beta w$ at fixed $x$. Its equation has the differentiated right side since the operator uses $x$ only. Writing $p=q_t$, $b_i=q_i$, expansion of the divergence expression for the wave operator gives
\[
 p_t=h^{ij}\partial_i b_j+L(p,b)+F,\qquad
 (b_i)_t=\partial_i p .
\]
Here $L$ is linear with smooth bounded coefficients given by the first derivatives of the metric, and $F$ is the negative differentiated source of (1). For each spatial multi-index $\alpha$ through order five differentiate this system, retaining the leading coefficients in front of the differentiated unknowns. The commutator with $h^{ij}\partial_i$ contains at most five spatial derivatives of $b$, since at least one derivative hits the coefficient. Form the sum
\[
 \mathcal E(t)=\sum_{|\alpha|\le5}\int
 \left(|\partial_z^\alpha p|^2+
 h^{ij}\partial_z^\alpha b_i\,\partial_z^\alpha b_j\right)d^3z .
\]
It controls all these squared norms by comparability. In its derivative the two highest terms combine into $2h^{ij}\partial_i[(\partial^\alpha p)(\partial^\alpha b_j)]$. Integration by parts differentiates only the coefficient. Terms from $h_t$, $L$, commutators and source are bounded by $C(\mathcal E+1)$ using $2|ab|\le a^2+b^2$ and the fixed spatial volume. Thus $|\mathcal E'|\le C(\mathcal E+1)$ with $\mathcal E(y^0)=0$, giving $\mathcal E(t)+1\le e^{C|t-y^0|}$ in either direction. All derivatives in the calculation exist by the chosen truncation.

For a compactly supported spatial function, integrating its mixed derivative $\partial_1\partial_2\partial_3$ from the three lower faces gives its value, bounded by the square root of the volume times the mixed derivative's $L^2$ norm. Apply this to $p,b$ through two spatial derivatives, and use the equations to bound their first time derivative. This controls all required mixed derivatives of $w$ through two in $x$ and two in $y$, uniformly. Thus the commutator remainder differentiated once in each variable and contracted with the transported fields is uniformly Lipschitz and zero at coincidence by antisymmetry.

## Choice of scale

Use the central geodesic and a half-duration $T=\kappa\lambda^2$ in Hubble units, i.e. $a=T/\lambda=\kappa\lambda$ in the scaled box, with $0<\kappa<\min(1,d/2)$. The dimensionless kernel of QEI.md is unchanged by rescaling if the unit timelike and null vectors in the scaled metric are $\lambda$ times the original vectors in those coordinates. In particular $T^4\nabla_k\nabla_{k'}W=a^4\nabla_{\tilde k}\nabla_{\tilde k'}\widetilde W$.

The Laurent expansion in the **scaled proper-time difference** has uniformly bounded smooth coefficients through every fixed order needed here, by the first part of the proof. Substitution of difference $ax$ and multiplication by $a^4$ give
\[
 A\le C a^2,\qquad B\le C a^4,\qquad
 L\le C a^4(1+|\log(a\lambda)|),\qquad D\le C(a^5+a^6).
\]
For $D$, the differentiated smooth imaginary part costs $C a^5|x|$ by the energy estimate. The residual log coefficient costs $Ca^6|x|^2$ by midpoint symmetry and two bounded derivatives. Contacts at zero have already been included in the poles. For $L$ the real logarithm of the scale is multiplied by the differentiated log coefficient, and higher orders vanish at coincidence. Hence $Q\le Q_0$ uniformly at fixed $\kappa$, since $\lambda^4|\log\lambda|$ is bounded on $(0,1]$.

Finally the second proper-time derivative of the null Ricci contraction in Hubble units is bounded above by $M/\lambda^4$ by scaling and the metric derivative bounds. Choose $\kappa$ smaller if needed so $M\kappa^2/30\le1/2$. In (4) of DEFICIT.md the averaged negative curvature margin is at least one. The point estimate therefore gives $Ng>\kappa^4\lambda^8/(8\pi Q_0)$, as claimed. Only the single selected negative point needs this control.

**What this resolves.** The obstruction now holds for smooth families with a fixed normalized neighborhood and local Hadamard form on it, without a separate uniform assumption on the causal propagator. Failure of this regularity at a scale of order $(Ng)^{1/8}$ does not entail Planckian curvature. For $Ng\ll1$ the dimensionless species length is $(Ng)^{1/2}$, much smaller. Neither exponent is asserted optimal.
