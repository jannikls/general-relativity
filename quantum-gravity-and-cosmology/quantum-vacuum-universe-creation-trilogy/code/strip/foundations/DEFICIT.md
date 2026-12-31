# From the cut to a state exclusion

Fix $H=H_f>0$, $g=GH^2$, $c=\hbar=1$. The spherical geometry has a regular center, one asymptotically flat end and a smooth radial foliation. The dimensionless exterior mass $2GMH=2^{-12}$ and shell label $q=1$ motivate the target. No wall, tunneling exponent or particular mass value is needed in the exclusions. A smooth source at the transition must itself satisfy the equations.

## Geometry and the exact signed test

Take the inward future radial null geodesic through $HR_{\rm area}=2$, with unit energy relative to the future normal to an areal slice and $n(HR_{\rm area})=\sqrt3 H$. Assume its two halves are affinely complete and $R_{\rm area}>0$ everywhere. In a regular ordered radial chart with time $t$ and inward coordinate null speed $b(t,r)$, any future causal competitor has $dr/dt\ge b$ with strict inequality for a timelike path. Subtract the inward ray equation. On compact subarcs the difference satisfies a linear differential inequality by writing the difference of the two $b$ values as a bounded divided difference times the radius difference. Multiplication by the integrating factor gives strict separation, precluding even a first detour through the center. Thus the line is achronal in that chart. The optical integral proof itself only needs regularity, positivity of the area radius and the stated affine intervals.

On the past half put $s=H|\lambda|$ starting at the cut, $k=dx/d|\lambda|$, $r=HR_{\rm area}$, $\theta=2r'/r$ and $\mathcal R=R_{kk}/H^2$. Primes here mean $d/ds$. For base metric $b_{ab}$ the mixed Christoffels of the sphere are $\Gamma^a_{AB}=-R_{\rm area}\nabla^a R_{\rm area}\gamma_{AB}$ and $\Gamma^A_{aB}=\partial_a\log R_{\rm area}\,\delta^A_B$. Inserting them in the Ricci contraction gives $\mathrm{Ric}^{(4)}_{ab}=\mathrm{Ric}^{b}_{ab}-2\nabla_a\nabla_b R_{\rm area}/R_{\rm area}$. In two dimensions the base Ricci tensor is proportional to the metric by the curvature symmetries. Hence
\[
 2r''=-r\mathcal R,\qquad
 \theta'=-\theta^2/2-\mathcal R,\qquad \theta(0)=-\sqrt3 .
 \tag{1}
\]
The two future derivatives agree at the cut because the radius is constant on its slice. Flipping the direction changes the sign.

Suppose $J(s)=\int_0^s\mathcal R$ converges to $I$. Ordinary improper convergence suffices. Then $W=\theta+J$ decreases weakly with $W'=-\theta^2/2$ and $W\ge I$. Otherwise take $W(s_0)<c<I$ and then $s\ge s_0$ large enough that $J>c$. Now $W-c<0$ and $(1/(W-c))'\ge1/2$ forever, impossible. As $W'(0)<0$, $I<-\sqrt3$. In fact $W\to I$ since a strictly larger limit would make $W'$ uniformly negative eventually. This also proves the exact identity
\[
 -I=\sqrt3+\frac12\int_0^\infty \theta^2 ds .
 \tag{2}
\]
For the future half with initial expansion $+\sqrt3$ the identical calculation gives $\int_+\mathcal R=\sqrt3-\int_+\theta^2/2$. Consequently **the full integral of total stress is strictly negative even without a future estimate**, provided both improper limits exist. A large numerical lower bound on its deficit does need more information.

For the specified tail $\int_+\mathcal R\le \sqrt3\,4e^{1/4}/27+\eta$, use
\[
 \mathcal C=\frac GH\int_{\mathbb R}T^{cl}_{kk}d\lambda,\qquad
 \mathcal D=-\frac GH\int_{\mathbb R}T^Q_{kk}d\lambda .
\]
The semiclassical tensor equation contracted on this **same** line yields
\[
 \mathcal D>
 d_{\min}+\mathcal C-\eta/(8\pi),\qquad
 d_{\min}=\frac{\sqrt3}{8\pi}(1-4e^{1/4}/27).
 \tag{3}
\]
This excludes total achronal ANEC and, for classical NEC and $\eta=0$, any theory proving $\mathcal D\le d_{\min}$. Equality fails. If the classical source has strictly positive integral it must be paid for too. No claim is made that every solution with the chosen cut has this particular future tail.

A second necessary condition is **local**. Some $s$ must satisfy $\mathcal R(s)<-3/2$. Indeed otherwise $(\theta+\sqrt3)'\le(\sqrt3-\theta)(\theta+\sqrt3)/2$. An integrating factor gives $\theta\le-\sqrt3$ throughout. This contradicts (2). The sign test at a single point will be converted into a constraint on all Hadamard states.

## Exclusion by one timelike sample

Use the minimal fields of [QEI.md](QEI.md), and classical NEC. At **each** past point of the line where $\mathcal R<-3/2$ suppose there is a timelike sampler as there, centered at that point, $T=\rho/H$, $\rho>0$. Use the actual affine $k$ at that point and choose the unit timelike velocity so that $|k\cdot\dot\gamma|=1$, always possible by a boost. Extend $k$ along the sampler by parallel transport. Assume the bounds (2) of QEI.md and the one-sided bound
\[
 \frac{d^2}{d\tau^2}R_{kk}(\gamma(\tau))\le E H^4,\qquad |\tau|\le T .
\]
There is no bound required on the first derivative. Define $K(u)=R_{kk}(\gamma(Tu))/H^2$. Twice integrating $K''\le E\rho^2$ about 0 and using the moments of $p^2$ gives the strict upper bound below. Null projection of the semiclassical equation all along the sampler and QEI (3) give the lower bound,
\[
 -8\pi Ng Q/\rho^4\ \le\int p^2 K\ <\ -3/2+E\rho^2/30 .
\]
Consequently a **necessary** condition for the line is
\[
 \boxed{\quad Ng>c_{\rm point}=
 \frac{\rho^4(3/2-E\rho^2/30)}{8\pi Q}.\quad} \tag{4}
\]
For a positive constant on the right, the first integer escaping this particular contradiction is $\lfloor c_{\rm point}/g\rfloor+1$. Uniform control for a range of radii with the same $Q$ and $E>0$ permits optimization at $\rho^2=30/E$ if available, by differentiating the cubic in $\rho^2$. Smoothness at one scale does not license this optimization. This proves a low-species no-go for **all** states and metrics meeting those bounds. There is no claim that all smooth AF metrics obey them.

The [local regularity theorem](LOCAL_SCALE.md) supplies a uniform bound for the cost directly from a rescaled metric hypothesis, including control of the off-diagonal commutator.
