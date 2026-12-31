# A reacting axial sheet with a sub-species-scale turn

## What the species assumption alone allows

Here is a counterexample to a **universal** obstruction inferred from the species cut and additivity. It solves a specified four-dimensional semiclassical Einstein equation on the same spacetime used to construct the quantum state. There is a compact direction and a negative vacuum stress. The compact direction, its boundary conditions, the state and the cosmological constant are choices for this test. None is inferred for a Kerr interior. In particular this example does **not** refute a bound for a particular asymptotically flat rotating collapse.

Use Planck units, signature $-+++$, $G_{ab}+\Lambda g_{ab}=8\pi\langle T_{ab}\rangle$, and
\[
 h=10^{-3},\qquad L=\frac{2(1-\sqrt{.19})10^{38}h}{1-h},
 \qquad H^2L^2=1/250 .
\]
Take any even $2\le N\le 10^{36}$. The fields are $N/2$ independent pairs of free, real, massless, minimally coupled scalars. Each pair is rotated by $\vartheta=\pi/3$ on traversing a spatial circle once. This flat internal boundary condition removes the zero mode. Locally the wave operators are ordinary scalar d'Alembertians. The per-real-field stress is identical, and the sum is exactly $N$ times that stress. The two components within a pair need not be statistically independent. These are different global data from $N$ independent periodic fields.

For a circumference $d$ proved to exist below, the solution is
\[
 ds^2=-dT^2+a(T)^2d\Omega_2^2+dz^2,\qquad
 a(T)=H^{-1}\cosh(HT),\qquad z\sim z+d,\qquad
 \Lambda=\frac32 H^2+\frac{NH^4}{16\pi}.
\]
In particular
\[
 (N/H^2)^{1/4}<d<2(N/H^2)^{1/4},\qquad
 H^2N<10^{-36},\qquad d/\sqrt N>10^9.
\]
Here $10^{-37}<H<10^{-36}$ follows already from $.43<\sqrt{.19}<.44$ and $15<\sqrt{250}<16$. This example has scale separation both in curvature and in the size of the compact dimension. A time-smeared fluctuation estimate is given below.

### Geometry and the optical test

For the three-dimensional factor the time and spatial mixed connections are $\Gamma^T_{ij}=a\dot a\,s_{ij}$ and $\Gamma^i_{Tj}=\dot a\,\delta^i_j/a$, with $s$ the unit two-sphere metric. The spatial connection is that of $s$. Thus the time-space and space-space sectional curvatures are $\ddot a/a$ and $(1+\dot a^2)/a^2$, both $H^2$. Components with a circle index vanish. In the product orthonormal frame the largest absolute Riemann component is $H^2$, and $R_{abcd}R^{abcd}=12H^4$. The curvature is parallel. In indices $\mu,\nu$ on the three-dimensional factor one gets
\[
 G_{\mu\nu}=-H^2g_{\mu\nu},\qquad G_{zz}=-3H^2.
\]
The symmetries of the state will give $\langle T_{\mu\nu}\rangle_1=p g_{\mu\nu}$ and $\langle T_{zz}\rangle_1=q$ per real field, with no mixed term. The two required scalar equations are
\[
 q-p=-H^2/(4\pi N),\qquad 3p+q=H^4/(32\pi^2).
\]
Indeed the difference and trace then solve every component with the stated $\Lambda$.

Choose $H\tanh(HT_0)=-h/L$. The null sheet $z=T-T_0\pmod d$ is a graph over $\mathbb R\times S^2$ even though it winds around the circle. Its generator $\ell=\partial_T+\partial_z$ is affine with $\lambda=T-T_0$ and $-\ell\cdot U=1$ for the parallel observer $U=\partial_T$. The normalized angular frame is parallel along each such ray. Rotations about a pole fix the corresponding axial generator. The sheet has zero shear, $R_{\ell\ell}=-2H^2$, and
\[
 t=\lambda/L,\qquad x=HL,\qquad
 D=\frac{a(T)}{a(T_0)}=\cosh(xt)-\frac{h}{x}\sinh(xt),
 \qquad f=D''/D=x^2=.004.
\]
The screen metric gives this distance directly. The same $f$ follows independently from $-4\pi L^2N(q-p)$. The transported curvature bound holds for the whole evolution. In particular $T_{\rm valid}=1/2$ in dimensionless affine time is permissible for this mean-field curvature test.

Both future null normals $\partial_T\pm\partial_z$ to a round section have expansion $2H\tanh(HT)$. Both change from negative to positive at
\[
 t_* = \operatorname{atanh}(h/x)/x,\qquad
 .25<t_*<.2501,\qquad D_* = \sqrt{1-h^2/x^2}>.9998 .
\]
The bounds follow by integrating $1/(1-u^2)$ between $0$ and $h/x$. Already at $s=1/4$, before the turn, for any reference with $0\le E_2\le b/(1-t)^2$ and $0\le b<10^{-30}$,
\[
 \int_0^s(f-E_2)dt\ \ge\ .001-b/3\ >\ .00068417663936 .
\]
This includes the original $N=100$ benchmark. The result is insensitive to clipping the reference at a smaller cap. It violates the proposed signed bound on an actual reacting solution with different global data. It respects the Wronskian necessary condition for a turn. In contrast the sheet in flat spacetime formed by inward null normals to a sphere of radius $L/h$ has $D=1-ht$, $R_{\ell\ell}=0$, and no turn through $t=1$. The ordinary massless Minkowski vacuum with zero renormalized cosmological constant has zero stress in the subtraction below. Thus even the direction of the test is not determined by the cap.

The positive expansion persists forever in the product solution. The circle stays static. Its compactness also prevents the winding generators from remaining achronal over long times, since at equal angles separated by one winding a timelike path at fixed $z$ joins their endpoints. This is a global cosmology with a trapped-to-expanding transition on closed sections. It makes no claim of a daughter region attached to a black hole.

## Constructing the state

The following derivation specifies the state, the subtraction and the error estimates. A formally negative source would not suffice for this test. Continue $T=-i\tau$ to the round three-sphere, of radius $H^{-1}$ and latitude metric $d\tau^2+H^{-2}\cos^2(H\tau)d\Omega_2^2$. Diagonalize the rotation of a pair over the complex numbers. One channel has wave numbers $k_j=(2\pi j+\vartheta)/d$, $j\in\mathbb Z$, and the other the opposite spectrum. The real two-component kernel is obtained by unitary conjugation of the two channels. All even spectral traces per real component coincide. In the range of $d$ in use, $|k_j|>H$.

For a single circle mode of mass $m=|k_j|$ the inverse of $-\Delta_{S^3}+m^2$ at geodesic distance $\rho$ is
\[
 G_m(\rho)=\frac{H}{4\pi}
 \frac{\sinh[\nu(\pi-H\rho)]}{\sin(H\rho)\sinh(\pi\nu)},
 \qquad \nu=\sqrt{m^2/H^2-1}.
\]
Indeed the radial Laplacian is $\partial_\rho^2+2H\cot(H\rho)\partial_\rho$. Multiplication by $\sin H\rho$ reduces the homogeneous equation to a constant-coefficient equation. Smoothness at the antipode and the unit flux of $1/(4\pi\rho)$ at the origin fix the solution. A difference of regular solutions has zero integrated gradient and mass norm by integration by parts. The full kernel has the Fourier factors $e^{ik_j(z-z')}/d$ in the first channel.

### Positivity, commutator and local singularity

One can verify the continuation without assuming that any Euclidean inverse defines a state. For each circle mode and spherical harmonic of order $l$ on the unit two-sphere set $a_E=H^{-1}\cos H\tau$. Let $y$ be the solution regular at the north cap of
\[
 (a_E^2 y')'=(l(l+1)+m^2a_E^2)y,\qquad y(0)=1.
\]
Regularity selects the power $l$ at the pole over the singular power $-l-1$. A regular nonzero solution cannot vanish at the equator, by integrating the equation against $y$ on the cap. The same identity gives
\[
 \gamma=-y'(0)>0,\qquad
 a_E(0)^2\gamma=\int_0^{\pi/(2H)}[a_E^2 y'^2+(l(l+1)+m^2a_E^2)y^2]d\tau.
\]
The Euclidean inverse for $\tau>\tau'$ is $y(\tau)y(-\tau')/[2a_E(0)^2\gamma]$, by the unit jump in negative weighted derivative. The Lorentzian mode kernel is therefore
\[
 w(T)\overline{w(T')},\qquad w(T)=y(iT)/\sqrt{2a_E(0)^2\gamma}.
\]
Continuation here means solving the continued ordinary differential equation from the equator. Its coefficients are regular for every real $T$. Directly $a^2(w\dot{\bar w}-\dot w\bar w)=i$ at zero and the equation preserves this identity. The mode sum is positive on tests by its sum-of-squares form and has the canonical equal-time commutator by completeness. Taking independent oscillators in their vacuum gives the Gaussian higher products by pairing creation with annihilation operators.

For convergence, the cap energy above minimizes the displayed positive functional at fixed equator value, by integrating the cross term against a zero-boundary variation. A linear ramp of width proportional to $(H+m+Hl)^{-1}$ bounds $\gamma$ above by a constant times $H+m+Hl$. On a fixed small equatorial interval a lower bound follows from the mass term if $|y|\ge1/2$ there, or from the gradient term by Cauchy-Schwarz up to the first $1/2$ crossing. The Lorentzian energy $|\dot w|^2+(m^2+l(l+1)/a^2)|w|^2$ has derivative in magnitude at most $4H$ times itself. Thus the mode data and any fixed number of derivatives grow at most polynomially in the labels on compact time intervals, enough for smooth tests by repeated spatial integrations by parts. The positive cap solution decreases towards the pole by its equation and the vanishing endpoint flux. On a smaller cap interval it and its derivatives have polynomial bounds up to the equator by the same equation. Hence the one-sided equator limits of the Euclidean kernel and its derivatives give distributional Cauchy data.

The rotation identities of the Euclidean inverse continue to the de Sitter Killing identities. Explicitly one applies the sum of the two Lie derivatives to the separated kernel, takes the equator limits from $\tau>\tau'$, and multiplies each time derivative by $i$. Rotations mixing the Euclidean time embedding coordinate with a spatial coordinate become boosts up to an overall factor of $i$. The four Cauchy data (value, each first derivative and the mixed derivative) of each such Lorentzian identity vanish. Commuting the Killing generators with the wave operators and solving the mode equations in the two variables proves the identities at all times. This also explains why the stress is isotropic on the de Sitter factor.

For clarity, the short-distance check can be done with heat kernels. The diagonal three-sphere heat kernel and its local off-diagonal form are
\[
 K_H(u,0)=\frac{H^3}{2\pi^2}\sum_{n\ge1}n^2 e^{-(n^2-1)H^2u},
\qquad
 K_H(u,\rho)=\frac{e^{H^2u}}{(4\pi u)^{3/2}}
 \sum_{r\in\mathbb Z}\frac{H\rho+2\pi r}{\sin H\rho}
 e^{-(\rho+2\pi r/H)^2/(4u)} .
\]
For the first formula, restrictions of homogeneous harmonic polynomials of degree $n-1$ on $\mathbb R^4$ have eigenvalue $(n^2-1)H^2$ by the polar Laplacian. Their dimension is $\binom{n+2}3-\binom n3=n^2$, since traces are the multiples of radius squared in the polynomial decomposition. The decomposition follows by removing the Laplacian recursively, using $\Delta(r^{2j}P_l)=4j(l+j+1)r^{2j-2}P_l$ for harmonic $P_l$. Polynomial restrictions are dense and the sphere has volume $2\pi^2/H^3$. For the second formula multiplication by $\sin H\rho$ reduces the heat equation to the one-dimensional heat equation with a constant $H^2$ term. The paired images give smooth limits at the poles and the central Gaussian integrates to unit mass as $u\downarrow0$. This verifies the kernel by uniqueness, also seen by taking each spectral coefficient. The circle kernel is the one-dimensional Gaussian summed over images with the rotation factors, equivalently its shifted Fourier sum by integrating the Gaussian against each mode.

Near coincidence the only singular term in the integrated product kernel is consequently from
\[
 \frac{H\rho}{\sin H\rho}\int_0^1
 \frac{e^{H^2u}}{(4\pi u)^2}
 \exp\!\left(-\frac{\rho^2+(z-z')^2}{4u}\right)du .
\]
All other terms are analytic in a smaller neighborhood by exponential image suppression at $u=0$ and the spectral gap at infinity. The integral has the leading coefficient $H\rho/(4\pi^2\sin(H\rho))$ multiplying inverse squared distance. Its log terms follow by expanding $e^{H^2u}$ and integrating each power, starting from the integral of $u^{-1}e^{-s/u}$ whose derivative is $-e^{-s}/s$. The continued inverse-square and logarithmic terms have the local Hadamard form. Their coefficients are fixed by the displayed heat equation and the unit flat singularity, which give the wave equation's singularity transport identities on continuation. The analytic remainder cannot affect these singular terms.

Here are details justifying the boundary value and its identification with the positive mode kernel. Put $c_0=(T+T')/2$, $s=T-T'$, $Z=z-z'$, $\alpha=\mathbf n\cdot\mathbf n'$ for the two unit angular vectors and $s_-=s-i\eta$ with $\eta>0$. Using the Euclidean embedding dot product with $\tau=i(c_0+s_-/2)$ and $\tau'=i(c_0-s_-/2)$ gives
\[
 J=\cos(H\rho)=\tfrac12[(1+\alpha)\cosh(Hs_-)-(1-\alpha)\cosh(2Hc_0)] .
\]
Near the equator and coincidence, $\rho^2=H^{-2}(\arccos J)^2$ is analytic in $J$ at one. Thus $\rho^2+Z^2$ factors as a nonzero analytic factor times $R_0^2-s_-^2$, where
\[
 R_0^2=H^{-2}\operatorname{arcosh}^2
 \left(\frac{2\cosh(HZ)+(1-\alpha)\cosh(2Hc_0)}{1+\alpha}\right).
\]
This follows by setting $J=\cosh(HZ)$ and using the nonvanishing derivative in $s_-^2$. The positive-definite quadratic part of $R_0^2$ in spatial separation permits smooth local spatial coordinates with radius $R_0$. Indeed the Taylor integral remainder writes $R_0^2$ as a quadratic form in the separation with smoothly varying positive matrix, whose positive square root gives such coordinates by the inverse function theorem.

The only pole is controlled by
\[
 (R_0^2-s_-^2)^{-1}=\int_0^\infty e^{-i\omega s_-}\frac{\sin(\omega R_0)}{R_0}d\omega.
\]
After spatial testing near coincidence the sine transform decays faster than any power, since its integrand is radius times a smooth even spherical mean with compact support, extended oddly through zero. The same holds for derivatives of the smooth factors and of the coordinate changes after integration against a test. This gives limits with all time derivatives at $s=0$ as well as a distributional boundary value. The log follows by its $s$ derivative $-2s_-/(R_0^2-s_-^2)$ and local integrability at $s=0$. Consequently the continuation solves the two wave equations in distributions by passage to the limit. Its data at the equator are the one-sided Euclidean data times the corresponding powers of $i$. They agree with the positive mode construction. Local uniqueness follows by the wave energy estimate in each variable on a smaller causal diamond. In particular one may integrate the energy density of a zero-data difference (including a squared-field term) on shrinking spatial balls, with boundary speed at least the local coordinate speed of light. The boundary flux is nonpositive by $2|uv|\le u^2+v^2$, and the volume derivative is bounded by a constant times the energy. For distributional data one may smooth in the spatial rotations and circle translations, which commute with the equations and preserve zero data on a slightly smaller ball. Taking the smoothings to the identity gives the same uniqueness. The isometries move the local check to every point.

The equator continuation also applies for all $Z$ away from coincidence, where the image formulas are regular in a small equatorial neighborhood. Fourier projection in $Z$ therefore gives the continuation of $G_m$ for each channel at short timelike separations. At any positive or negative timelike separation, de Sitter invariance reduces that channel to an ordinary differential equation in geodesic time with smooth coefficients away from zero (the continued radial equation). The initial coincidence prescription and uniqueness on each open half-line give $G_m(i(T-T'-i0))$ along a common timelike geodesic. In the strip $0<-\operatorname{Im}(T-T')<\pi/H$ the sum converges absolutely by the exponential in the numerator divided by $\sinh(\pi\nu)$.

## Renormalization and the finite pressure difference

All traces below are per real component. Specify the subtraction by the regularized Euclidean Gaussian effective action on the product, with proper-time cutoff $\delta$ in squared Planck lengths. Write $V=2\pi^2d/H^3$, $P=-\Delta$ on the twisted fields, and $c=(4\pi)^{-2}$. Use
\[
 W_\delta=-\tfrac12\int_\delta^\infty
 \operatorname{Tr}(e^{-uP})\frac{du}{u}
 +\frac{cV}{2}\left(\frac1{2\delta^2}+\frac{H^2}{\delta}
                     -\frac{H^4}{2}\log\delta\right).
\]
This fixes the finite local convention and takes the log scale to be one. The three subtraction densities on this product are local, proportional respectively to $1$, $R$ and $R^2$. The diagonal kernel is $cu^{-2}e^{H^2u}$ up to exponentially small images, so the limit and the two scale derivatives exist by direct expansion. The extra terms are independent of the twist and circumference per unit volume. One may equivalently use the full local heat coefficients as counterterms, since their restrictions to this family and both their scale derivatives agree. No unknown nonlocal term is included.

Here is a check that this computes the continued scalar stress. A real normalized Euclidean eigenmode with eigenvalue $\xi$ has Gaussian variance $1/\xi$, regularized to $e^{-\delta\xi}/\xi$ by the proper-time integral. Differentiating the first term of $W_\delta$ with respect to $\xi$ gives half that variance. Differentiating its Rayleigh quotient with respect to $g^{ab}$ gives the integral against $\delta g^{ab}$ of
\[
 \nabla_a\psi\nabla_b\psi-
 \tfrac12g_{ab}(|\nabla\psi|^2-\xi\psi^2).
\]
Thus twice the inverse-metric variation per unit volume is point splitting with this regulator and the metric contact term $g_{ab}K(\delta)/2$, where $K$ is the product diagonal kernel. The contact term is local in the limit after removal of its powers and is retained in this convention. The short-distance computation above shows that removing the heat singularities leaves the same state-dependent smooth remainder under continuation. Spatial stresses continue without a sign change. Isotropy fixes the time component. Every tensor obtained here is a constant linear combination of the two parallel metric blocks and is conserved. The invariant scale derivatives suffice to determine both coefficients, since the isometries forbid all others.

Write $r=1/H$. At finite cutoff $q=-\partial_{\log d}W_\delta/V$ and $p=-\partial_{\log r}W_\delta/(3V)$. Each eigenvalue splits into circle and sphere pieces, each scaling as the inverse square of its own length. Before counterterms the trace $3p+q$ is therefore $K(\delta)$ by integrating $\xi e^{-u\xi}$. The counterterm trace is $-c(\delta^{-2}+H^2/\delta)$, leaving exactly $cH^4/2$. For the difference $q-p$ the raw integrand is
\[
 K_c\,\partial_u K_H/3-K_H\partial_u K_c
\]
with both kernels on the diagonal and $K_c$ the circle kernel. The counterterm difference is $-cH^2(1/\delta-H^2\log\delta)/3$. This fixes in particular the sign of the null stress.

### A uniform bound sufficient to solve the Einstein equations

Use $y=u/d^2$, $\beta=H^2d^2$, $a_0=d^{-2}$ and set
\[
 \begin{split}
 C(y)&=\sum_{j\in\mathbb Z}\cos(j\vartheta)e^{-j^2/(4y)}
      =\sqrt{4\pi y}\sum_{j\in\mathbb Z} e^{-(2\pi j+\vartheta)^2y},\\
 P_0(y)&=e^{\beta y}B(\beta y),\qquad
 B(v)=1+2\sum_{n\ge1}(1-2\pi^2n^2/v)e^{-\pi^2n^2/v}.
 \end{split}
\]
Here $B$ follows by taking the removable limit at $\rho=0$ in the image formula. Thus $K_H=(4\pi u)^{-3/2}P_0$ and $K_c=(4\pi u)^{-1/2}C$. Cancellation of the derivatives of the explicit powers gives the exact dimensionless integral
\[
 d^4(q-p)=c\int_0^\infty y^{-2}
 \left(\frac{P_0'C}{3}-P_0C'
 -\frac{\beta}{3}[1+\beta y\,\mathbf 1_{y<a_0}]\right)dy. \tag{1}
\]
The reference at $\beta=0$ equals $-\kappa$, where
\[
 \kappa=\frac4{\pi^2}\sum_{j\ge1}\frac{\cos(j\pi/3)}{j^4},\qquad
 .15<\kappa<.25 .
\]
Indeed $\int_0^\infty y^{-4}e^{-j^2/(4y)}dy=128/j^6$, giving absolute summability of the integrated image derivatives. The first cosine is $1/2$ and the remaining unweighted sum is bounded by $1/16+\int_2^\infty s^{-4}ds$. Even the elementary bounds $3.14<\pi<22/7$ suffice here.

The reference constant can also be evaluated exactly. On the unit interval let $B_4(s)=s^2(1-s)^2-1/30$ and extend periodically. Its mean is zero, the values and the first two derivatives agree at the ends, and the third derivative jumps by $-24$ across one period boundary. Four integrations by parts give its nonzero complex Fourier coefficients $-24/(2\pi n)^4$. Absolute convergence and Fourier orthogonality identify the continuous sum with $B_4$. At $s=1/6$ this gives
\[
 \kappa=-\frac{4\pi^2}3 B_4(1/6)=\frac{91\pi^2}{4860}.
\]

For the whole closed interval of trial circumferences, $\beta\le4H\sqrt N<4\cdot10^{-18}$ and $1<d^2<10^{56}$, so $\log(1/a_0)<130$. The following loose bounds are included to distinguish a finite-curvature solution from simply postulating the flat Casimir value.

* For $0<v\le1$ one has $|B-1|+|vB'|\le4v^4$. Indeed each paired image is bounded by $2(1+5M+2M^2)e^{-M}$ with $M=\pi^2 n^2/v>9$. Use $1+5M+2M^2\le3M^2$, $e^{-M}\le 6!/M^6$ and $\sum n^{-8}<2$. Consequently for $\beta y\le1$,
\[
 |P_0-1|\le14\beta y,\qquad
 |P_0'-\beta-\beta^2 y|\le20\beta^3y^2,\qquad
 |P_0'|\le22\beta.
\]
These follow by the exponential series with $e^v<3$. For $0<y\le1$ the circle images similarly give $|C-1|\le128 y^2$ and $|C'|\le384y$, using the second and third powers respectively in $e^{-s}\le j!/s^j$ and $\sum n^{-4}<2$. In the integrand minus its reference, expand $P_0'C=P_0'+P_0'(C-1)$. The absolute integral on $(0,1)$, before the factor $c$, is then at most $6400\beta+\beta^2\log(1/a_0)$.
* For $v=\beta y\ge1$ the spectral form $P_0=(4/\sqrt\pi)v^{3/2}\sum_{n\ge1} n^2e^{-(n^2-1)v}$ bounds the function and its derivative. Use $e^{-(n^2-1)v}\le2^{-(n-1)}$ and the sums of $n^2$ and $n^4$ against these weights, respectively $12$ and $300$ by differentiating the geometric series. Combining with the small-$v$ bounds gives
\[
 |P_0-1|\le40\beta y(1+y)^2,\qquad
 |P_0'|\le1000\beta(1+y)^2.
\]
For $y\ge1$ the Fourier form gives $|C|+|C'|\le40\sqrt y\,e^{-y/2}$. In fact $|2\pi j+\vartheta|\ge1+|j|$, $s e^{-s/2}\le1$, and $\sum_j e^{-(1+|j|)^2 y/2}<3e^{-y/2}$. The absolute integral of the difference from $1$ to infinity is bounded before $c$ by $60000\beta\int_1^\infty y^2e^{-y/2}dy+\beta/3<10^6\beta$.

Together these prove
\[
 |d^4(q-p)+\kappa|<10^4\beta<4\cdot10^{-14}. \tag{2}
\]
They also give continuity in the trial parameters by domination, with the single subtraction breakpoint immaterial. At $d=(N/H^2)^{1/4}$ the required value of $-d^4(q-p)$ is $1/(4\pi)$, strictly smaller than the actual one by (2). At twice that circumference the required value is $4/\pi$, strictly larger. Continuity supplies an exact solution in between. This is existence, without a uniqueness assumption or a claim that the radius is dynamically stabilized. At **any** such root
\[
 1.2344647212957
 <[4\pi(\kappa-4\cdot10^{-14})]^{1/4}
 <\frac{d}{(N/H^2)^{1/4}}
 <[4\pi(\kappa+4\cdot10^{-14})]^{1/4}
 <1.2344647212959.
\]
The outer rational bounds can be checked by taking fourth powers and using $3.14159265358979323<\pi<3.14159265358979324$. For example, the tangent addition formula gives $\pi/4=4\arctan(1/5)-\arctan(1/239)$, and the first twenty alternating terms in each arctangent with the next term as error imply those bounds.

### Varying the count and testing the interpretation

For an explicit comparison at a common circumference, take $N_2=10^{36}$ and any solution $d$ just found at $H_2=1/(\sqrt{250}L)$. At $N_1=N_2/100$ keep $d$, the rotation and the state prescription. Vary $H_1$ from $H_2/20$ to $H_2/5$. The error proof for (2) still applies since $d$ stays fixed and $\beta$ only decreases. The required $H_1^2d^4/(4\pi N_1)$ ranges from $1/4$ to $4$ times its value at the high-count solution, bracketing the actual value. Thus some low-count solution has $H_1^2L^2<.004/25<h$. Its distance is still contracting at $t=1$ because $x\tanh x<x^2$ for $x=H_1L>0$. At high count the same initial normalized optical data turn by $t=.2501$.

The trace equation **retunes $\Lambda$** across this last comparison. It is not a one-parameter experiment with every other coupling fixed. Conversely, if $\Lambda$ is fixed in this product family then $\Lambda=3H^2/2+NH^4/(16\pi)$ makes $H^2$ decrease with $N$ and the circumference condition must readjust. Both statements follow from the same Einstein equations. Counting fields alone cannot select how geometry, couplings and boundary data change.

## A fluctuation check

One can test more than the mean curvature here. Follow the timelike geodesic of fixed angles and $z$, with the parallel projection $\ell=\partial_T+\partial_z$. Smear the total null stress over $T$ with the normalized Gaussian of standard deviation $d$. This is a timelike sampling experiment. Its relative standard deviation is less than $2000/\sqrt N$, hence less than $2\cdot10^{-15}$ at $10^{36}$ fields.

To verify this, let $\tau=T-T'$ and $Z=z-z'$. Write $W_{ab}(\tau,Z)$ for the pair covariance with equal angular coordinates. In either complex channel substitute $\rho=i\tau$ into $G_m$ above, sum over $k_j$ with the circle factor, and take boundary values from below the real $\tau$ axis. The geodesic separation formula follows directly in the hyperboloid embedding $(H^{-1}\sinh HT,H^{-1}\cosh HT\,\mathbf n)$ at fixed unit $\mathbf n$. The derivative covariance is $C_{ab}=-(\partial_\tau+\partial_Z)^2 W_{ab}$ at $Z=0$.

On $\tau=u-id$ for real $u$, displace both arguments by the same complex $s$ with $|s|\le d/4$. Put $\epsilon=Hd$, $K_j=|2\pi j+\vartheta|$. Then $\operatorname{Re}(iH(\tau+s))$ lies between $3\epsilon/4$ and $5\epsilon/4$, so the sine denominator has modulus at least $\epsilon/2$. Moreover $\nu\epsilon=\sqrt{K_j^2-\epsilon^2}>.99K_j$. Bounding the two exponentials in the numerator and using $1-e^{-2\pi\nu}>2/3$ bounds the hyperbolic sine ratio by $3e^{-.75\nu\epsilon}$. The circle factor costs at most $e^{K_j/4}$. Therefore each channel is bounded by
\[
 \frac{3}{2\pi d^2}\sum_{j\in\mathbb Z} e^{-.49(1+|j|)}<3/d^2
\]
on the disk. The same holds for any matrix element after unitary conjugation. The Cauchy estimate for the second derivative gives $|C_{ab}(u-id)|<100/d^4$.

The boundary prescription also works for the products in the variance. In fact along this geodesic each mode is a multiple of
\[
 \frac{e^{-i\nu H\tau}-e^{-2\pi\nu}e^{i\nu H\tau}}
 {(1-e^{-2\pi\nu})\,i\sinh(H\tau)}.
\]
The terms without exponential suppression have positive frequency. At the real pole, $(i(\tau-i0))^{-1}=\int_0^\infty e^{-i\omega(\tau-i0)}d\omega$. Thus after multiplying by smooth factors the pole powers give only polynomial frequency weights on this half-line by convolution. Derivatives in $Z$ and $\tau$ also cost at most polynomial weights. Testing against smooth compact samples or the Gaussian gives rapid decay at large sums of positive frequencies. Negative frequencies carry the displayed exponential, controlling any large cancellations. This verifies the weak products by the same lower-half-plane limit, including the sum over labels. Equivalently the weighted sums on a displaced contour converge absolutely before taking that limit.

For a Gaussian state the connected contraction of two null stresses is $2\sum_{ab}C_{ab}^2$, since the stress differs from the derivative square only by state-independent terms in this projection and the two cross-pairings agree. At most $2N$ ordered pairs contribute. The double time smearing gives the single weight $e^{-\tau^2/(4d^2)}/(2\sqrt\pi d)$. For the boundary distribution one can integrate first just below the real axis and shift the contour to $\operatorname{Im}\tau=-d$. The same exponential bounds on every closed substrip away from zero, with smaller disks if necessary, justify this by absolute convergence and Gaussian decay at the vertical ends. The limit at zero is thereby finite and the displaced weight has absolute integral $e^{1/4}$. This gives
\[
 \operatorname{Var}\le4N\,e^{1/4}10^4/d^8,\qquad
 |\operatorname{mean}|=N|q-p|>.14N/d^4
\]
by (2), proving the claim. This check covers a particular smeared observable. It gives no bound on a restriction of the quantum noise to a single null line, on retarded metric fluctuations, or on the stability of the product solution to general perturbations.

## Where a Kerr argument still needs new input

The counterexample rules out making the mass-dependent curvature ceiling by itself into the proposed integrated bound. It also checks why a negative constant vacuum contribution proportional to $g_{ab}$ would not work. The driving term here is the **anisotropic** difference $q-p$. The circle provides a scale $d$ distinct from both $H^{-1}$ and $\sqrt N$. The finite stress of order $N/d^4$ is sustained over macroscopic affine time. There is no inverse-square late-time clock or stationary polar spectrum in this construction.

For Kerr one needs a bound on the state-dependent, transported stress on a particular reacting sheet. Even an exactly known stationary limit cannot specify the finite-time covariance on that sheet. The comparison above neither produces a rotating in-state nor supplies a collapse-to-product matching. The species assumption, regularity, the initial optical distance and slope, the Einstein equation and additivity admit the exhibited turn. Extra conditions on the topology, state, gravitational couplings, collapse data and their evolution could still exclude it in the intended black-hole problem.

The separate fixed-coupling calculation in original compares two counts with a single choice of renormalized couplings, now using massive periodic real fields.
