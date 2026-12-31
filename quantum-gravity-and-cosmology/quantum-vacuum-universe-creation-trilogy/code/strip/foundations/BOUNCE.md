# A self-consistent countertest on the high-curvature branch

This example keeps the four-dimensional field equations, Hadamard condition, smooth center, past regularity, complete achronal line and a **strictly negative full integral**. It changes the spatial end to a closed universe and exceeds the curvature scale per species. The normalization is comoving at a bounce. There is no upstream seed mass or prescribed areal cut.

## A state with all components calculable

Use the conformal theory and finite prescription in [HADAMARD.md](HADAMARD.md). Let $ds^2=a(\eta)^2(-d\eta^2+d\Omega_3^2)$ with $a>0$, proper time $dt=a\,d\eta$. With $d$ the angular separation on the unit three-sphere, use the product of $N$ copies of the Gaussian vacuum
\[
 W(x,x')=\frac1{8\pi^2a(\eta)a(\eta')}
 \frac1{\cos(\eta-\eta'-i0)-\cos d}.
 \tag{1}
\]
The sphere has sectional curvature one by the Euclidean embedding with shape operator the identity. Substitution in the divergence formula for $\Box$ and $R=6(a''/a^3+1/a^2)$ gives
\[
 (\Box-R/6)(a^{-1}f)=a^{-3}(-\partial_\eta^2+\Delta_3-1)f .
\]
Primes on $a$ here denote conformal derivatives. On the cylinder, define $K_n(d)=\sin(nd)/\sin d$, $n=1,2,\ldots$, continued at the poles. It is smooth by the sine recurrence and solves $(\Delta_3+n^2-1)K_n=0$ by the radial expression $\partial_d^2+2\cot d\,\partial_d$. Convolving two kernels of the same index gives a radial solution about the second center, hence a multiple of $K_n$ (multiply by $\sin d$ to obtain the sine ODE). At coincidence the convolution is $4\pi\int_0^\pi\sin^2(nd)dd=2\pi^2$. Thus $P_n=nK_n/(2\pi^2)$ is a real symmetric projection kernel. It is positive by writing its quadratic form as the squared norm of the projection. Different indices are orthogonal by integration by parts.

The projections sum to the identity. For a smooth test function take the spherical mean $f_0(d)$ about the evaluation point. It is even and smooth at either pole by the normal coordinate Taylor expansion and angular integration. The sine series of $\sin d\, f_0(d)$ converges with all derivatives by repeated integration by parts on its smooth odd periodic extension. It recovers the function since damping by $r^n$, $0<r<1$, gives convolution with $(1-r^2)/(1-2r\cos d+r^2)$ using measure $dd/(2\pi)$ on the circle. This kernel has mass one by its geometric series and tends uniformly to zero away from zero. The derivative of the undamped sine series at zero therefore gives $f_0(0)$ and is exactly $\sum_n P_n f$ at that point.

Consequently $\sum_n e^{-in(\eta-\eta'-i\epsilon)}P_n/(2n)$ has positive type and the canonical commutator in the limit (differentiate at equal time and use completeness). Summing the geometric series gives (1) after the two scale factors. The canonical momentum is $a^2\partial_\eta\phi$, so the scale factors cancel at equal times in the commutator. The bisolution property follows termwise by testing against smooth compact time functions. These projections give a Fock realization using the sum of their ranges as one-particle space, modes $e^{-in\eta}/(a\sqrt{2n})$ and symmetric tensor powers. The annihilator contracts against the test mode with factor $\sqrt j$ on the $j$-particle sector. The adjoint adds one, giving the canonical relation by separating the added particle from the other contractions. The vacuum two-point function is precisely the sum above.

### Local Hadamard check

Write $F=a(\eta)a(\eta')(\cos(\eta-\eta')-\cos d)$. Locally $F=\sigma b$ with $b$ smooth, $[b]=1$. Indeed the null cones agree because conformal rescaling changes the connection on two equal null tangents by a vector parallel to the tangent. In exponential coordinates about the second point the cone is $t^2=|z|^2$. A smooth function vanishing on this cone is smoothly divisible by $t^2-|z|^2$. To check the vertex, for fixed $z$ subtract linear interpolation in $t$ at $t=\pm r$, $r=|z|$, which is zero. The quotient is the second divided difference at $t,r,-r$, a smooth even function of the independent variable $r$ by the integral of the second derivative on the unit two-simplex (twice the fundamental theorem of calculus). Substitution $r=|z|$ is smooth by Taylor expansion to arbitrarily high even orders with derivative bounds on the residual. The quadratic term of $F$ fixes $[b]$. This works smoothly in the base point as well.

Distributionally $8\pi^2 W=b^{-1}/\sigma_+$. Away from the vertex this follows by using the vanishing factor as coordinate and the same time orientation. Indeed $1/(s+i0)$ acts by principal value minus $i\pi\delta(s)$, as seen by subtracting the test value at zero and integrating the imaginary kernel. At the vertex there is no contact term. Both sides on tests supported at scale $\epsilon$ about the vertex, with bounded rescaled smooth norms, are $O(\epsilon^2)$. For the left side factor the denominator into the two sines of half the time difference plus or minus $d/2$. Removing their smooth nonzero sinc factors gives the flat kernel in time and geodesic polar coordinates of the unit sphere. For the right side use exponential coordinates. In each case the kernel is homogeneous of degree $-2$ in four variables times smooth factors, giving the stated bound after rescaling. A cutoff shrinking to zero thus removes the vertex without changing equality.

At non-null separation the field equation for $b^{-1}/\sigma$ implies $(2D+d_{\sigma})b^{-1}=\sigma P b^{-1}$ in the transport notation of HADAMARD.md ($d_{\sigma}=\Box\sigma-4$). On the cone this gives $b^{-1}=U$ by uniqueness with initial value one. Therefore $(b^{-1}-U)/\sigma$ is smooth by the division argument and $PU$ is smoothly divisible by $\sigma$. It follows that $v_0$ vanishes on the cone. Inductively $V^{(j)}$ is divisible by $\sigma^{j+1}$. Indeed if $V^{(j)}=\sigma^j f$ for $j\ge1$, the equation $PV^{(j)}=\sigma^j Pv_j$ implies $(2D+2j+2+d_\sigma) f=0$ on the cone, and boundedness at the vertex forces $f=0$ there. Thus the log subtraction leaves a remainder of arbitrarily high prescribed differentiability as $j$ increases. This proves the claimed state condition directly.

## Stress and the integration constant

Write $h=\dot a/a$ with dot now in proper time and $X_{\rm phys}=h^2+1/a^2$. The curvatures of time and spatial planes are $\dot h+h^2$ and $X_{\rm phys}$ respectively, by the connection of the scaled sphere. Contracting gives $K-S=-12X_{\rm phys}(\dot h+h^2)$. The state (1) is spatially invariant. Integrating conservation with the trace (4) of HADAMARD.md, using $\dot X_{\rm phys}=2h(\dot h-1/a^2)$, gives
\[
 \rho_Q=\frac{N X_{\rm phys}^2}{960\pi^2}+\frac{D_0}{a^4},\qquad
 \rho_Q+p_Q=-\frac{N X_{\rm phys}(\dot h-1/a^2)}{720\pi^2}
                   +\frac{4D_0}{3a^4}.
 \tag{2}
\]
The trace determines the pressure also at $h=0$.

For this state $D_0=0$ for every $a$. To see this first use $a=\sec\eta$ on a de Sitter interval. The embedding $(\tan\eta,\sec\eta\,\omega)$, $|\omega|=1$, in five-dimensional Minkowski space has that induced metric and position vector as unit normal. The denominator in (1), including the scale factors, equals one minus the embedding inner product. Hence the local two-point function, with its time prescription, is invariant under the time-oriented de Sitter group. The covariant subtraction has the same invariance. Spatial rotations and boosts at a point then require the stress to be proportional to the metric. In (2) this fixes $D_0=0$. Now join any positive scale factor near a chosen time to a remote translated de Sitter segment using a smooth cutoff of its logarithm. Conservation gives the same $D_0$ on the entire auxiliary connected interval. Both (1) near the chosen point and the local subtractions there are unchanged by this operation. This proves the assertion without assuming that interpolating scale factors solve gravity.

## Exact bounce with a complete line

Take $H=H_f$, $Ng=90\pi/128$ where $g=GH^2$. One can choose $N$ arbitrarily large and $g$ accordingly small. Put $a_b=(H\sqrt{384})^{-1}$ and $y=a/a_b$. Use a homogeneous classical canonical scalar with
\[
 V_{\rm phys}=3H^2/(8\pi G),\qquad \dot\phi^2/2=95 V_{\rm phys}/y^6 .
\]
Then $a^3\dot\phi$ is constant with a fixed sign, so the scalar equation holds on the flat plateau. Its total excursion is finite by the exponential asymptotics below. One may shift the initial field far enough to stay on the plateau of [CENTER.md](CENTER.md). Write $X=X_{\rm phys}/H^2$. The $00$ equation $3X_{\rm phys}=8\pi G(\rho_{cl}+\rho_Q)$ becomes
\[
 X-X^2/512=1+95/y^6,\quad
 X(y)=256\left(1+\sqrt{1-1/128-(3/4-1/128)y^{-6}}\right).
\]
Choose this upper root, $X(1)=384$, $X'>0$, $X<512$. Define $v(y)=\sqrt{X(y)-384/y^2}$ and use
\[
 H|t|=\int_1^y\frac{dz}{zv(z)} .
\]
The radicand has a simple zero at one and is positive above it. Substituting $z=1+w^2$ gives a smooth even positive integrand near zero with an odd primitive of positive derivative. Inverting and squaring gives smooth even $y(t)$ through the bounce. At either end $v\to\sqrt{X(\infty)}$ with $O(y^{-2})$ error, so $|t|$ diverges logarithmically and $a$ grows exponentially. The curvatures are bounded. Differentiating gives
\[
 h=\operatorname{sgn}(t)H v,\qquad
 \dot h-1/a^2=H^2 y X'(y)/2>0,
\]
by continuity also at zero. Differentiating the $00$ equation and using conservation gives $-2(\dot h-1/a^2)=8\pi G(\rho+p)$ at $h\ne0$, hence throughout by continuity. This is the remaining spatial equation together with $00$, since the Einstein tensor has pressure $-2(\dot h+h^2)-X_{\rm phys}$. All off-diagonal components vanish by symmetry. Thus all tensor components and the state are consistent. The sign switch is passed since $NG X_{\rm phys}=Ng X\ge270\pi>180\pi$.

The full conformal duration is strictly less than $\pi$. Indeed
\[
 2\int_1^\infty \frac{\sqrt{384}\,dy}{y^2 v(y)}
 <2\int_1^\infty\frac{dy}{y\sqrt{y^2-1}}=\pi
\]
by $X(y)>384$ for $y>1$. Launch a radial null geodesic inward from the equator at the bounce. In conformal time its spatial path follows a unit-speed great circle, always off either pole. Each subarc minimizes spherical distance, since the change of polar angle from its starting point is bounded by the length of any competitor. A timelike path would have strictly smaller spatial length than the elapsed conformal time. This proves achronality. The cyclic great-circle momentum gives $dt/d\lambda=1/y$ when normalized at the bounce. Affine length diverges both ways. More generally the spatial geodesic equation is parallel transport of $a^2 d\omega/d\lambda$ on the unit sphere, so timelike proper time also diverges at the two ends by $a\ge a_b$. Constant-time slices are compact Cauchy surfaces by the unit conformal speed bound.

On **each** half of the line
\[
 -\frac G H \int_{\rm half}(T^Q+T^{cl})_{kk}d\lambda
 =\frac{1}{8\pi}\int_1^\infty\frac{X'(y)}{y v(y)}dy
 \ \ge\ \frac{X(2)-384}{16\pi\sqrt{512}}>d_{\min}.
\]
This follows from $R_{kk}=-2(\dot h-1/a^2)/y^2$. Convergence holds at the simple root and at infinity where $X'=O(y^{-7})$. The classical integral is positive and finite separately. For the last strict comparison $X(2)>500$ by squaring, $\sqrt{512}<23$ and $d_{\min}<2/(8\pi)$. Thus in this normalization the quantum deficit even exceeds the numerical target plus the classical integral on the complete line.

**Limit of the countertest.** The bounce has no spatially flat end, the equator at the bounce is marginal, and the cut and normalization differ from the exterior-seeded experiment. It is an exact solution of the specified semiclassical equations on the upper branch. Neglected corrections are not shown to be small at this species scale. No inference about controlled universe creation or about saturation of the minimal-field bound follows.
