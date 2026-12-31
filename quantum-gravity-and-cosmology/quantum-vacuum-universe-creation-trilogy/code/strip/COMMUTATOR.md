# Separated time tests for the differentiated causal propagator

Here is the off-diagonal estimate used in [SCALE.md](SCALE.md). It uses the wave equation twice, first for the singular response of a time-dependent point source, then for a finite-energy difference. It avoids propagation of bounds on high derivatives of a long Hadamard series. All constants denoted by $C$ may increase and are uniform in the indicated metric class.

## Statement in rescaled coordinates

Consider a time separation comparable to $d$, where $c\lambda\le d\le C_0\sqrt\lambda$, $0<\lambda\le1$. Use coordinates centered on a straight timelike sampler, scaled by $d$, and divide the line element squared by $d^2$. After a bounded linear change choose the sampler $(t,0)$ and spacelike slices, with metric Minkowski at the center (a bounded constant time scaling is harmless). On a fixed box assume the scaled metric $g$ and inverse are uniformly bounded, with
\[
 |\partial g|\le C d,\qquad |\partial^2g|\le C d^2,\qquad
 |\partial^3g|\le C d^3/\lambda .
\]
We work at sufficiently small $d$, with enough room for both causal cones up to an intermediate slice. In this appendix $g$ denotes the metric.

Use two test densities acting on a scalar by
\[
 J_a(\phi)=\int a^\mu(t)\partial_\mu\phi(t,0)\,dt .
\]
Their supports in time have bounded length and are separated by a positive constant. The earlier and later tests have coefficients $a,b$ satisfying
\[
 \max_{j\le2}|\partial_t^j a|\le M_a,\qquad
 |\partial_t^3 a|\le M_a(1+d/\lambda)
\]
and the same for $b$. For the causal propagator $E_g$ (acting on densities) we claim
\[
 \boxed{\quad |E_g(J_b,J_a)|\le C M_aM_b d^2(1+d/\lambda).\quad} \tag{1}
\]
The pairing means the spatial mollifier limit. We can work with smooth tests and then approximate. No null condition on the two coefficients is required. The gain $d^2$ comes from comparison with a flat metric matching the full first jet along the sampler.

## Make the comparison metric

Let $P_\mu(t)$ be four Minkowski vectors with Gram matrix $g_{\mu\nu}(t,0)$, obtained from matched initial data by $P_\mu'=\Gamma^\nu_{0\mu}(t,0)P_\nu$. Differentiating the Gram matrix verifies the claim by metric compatibility and uniqueness of the linear system. Take $Z'=P_0$ and use the flat coordinate map
\[
 Y(t,z)=Z(t)+P_i(t)z^i+\tfrac12\Gamma^\mu_{ij}(t,0)P_\mu(t)z^iz^j.
\]
At $z=0$, $Y_\mu=P_\mu$ and $Y_{\mu\nu}=\Gamma^\rho_{\mu\nu}P_\rho$. Thus $g_0=Y^*\eta$ agrees with $g$ through first derivatives there. On a fixed box $Y$ is a small $C^1$ perturbation of a constant isometry in the chosen coordinates, hence injective by integrating its derivative on segments. In particular its cones are uniformly controlled.

Put $A^{\mu\nu}=\sqrt{|\det g|}g^{\mu\nu}$ and similarly $A_0$. With $B=A_0-A$ and $r=|z|$,
\[
 |B|\le C d^2 r^2,\qquad
 |B_t|\le C d^2(1+d/\lambda)r^2. \tag{2}
\]
Indeed $\Gamma,\partial\Gamma,\partial^2\Gamma$ are bounded by $C d,Cd^2,C(d^2+d^3/\lambda)$ respectively. The coefficients of the linear and quadratic spatial terms in $DY$ are $O(d),O(d^2)$ and their time derivatives are $O(d^2),O(d^2+d^3/\lambda)$. Taylor's formula in space, including after one time derivative, proves (2). All second derivatives of $Y$ are bounded since $d^3/\lambda\le C d$. Also $P',P'',P'''$ are uniformly bounded. This construction needs no uniform bounds on a geodesic exponential at separation $d$.

## Flat response and the singularity at the source

Use the retarded solution $\Phi$ for $A_0$ and $J_a$. The flat retarded kernel in inertial coordinates is, up to sign, $\delta(\Delta t-|\Delta z|)/(4\pi|\Delta z|)$. To verify it on a test, take the normalized spherical average $F(t,r)$, for which averaging $\Delta$ gives $F_{rr}+2F_r/r$ by integration of angular derivatives. The pairing with $\Box$ is $\int_0^\infty[(\partial_r^2-\partial_t^2)(rF)]_{t=r}dr=-F(0,0)$ by integration along the cone. The opposite sign gives the inverse. Time reversal gives the advanced kernel. We can compute in the flat chart since only cones up to the separating slice are needed, all strictly internal spatially.

Away from $r=0$ we have
\[
 |\Phi|\le CM_a r^{-2},\qquad
 |\partial\Phi|\le CM_a r^{-3},\qquad
 |\partial_t\partial\Phi|\le CM_a(1+d/\lambda)r^{-3}. \tag{3}
\]
Here is the differentiation argument, including why the last estimate loses no extra inverse power of radius. For a point source at spatial label $w$ define $\Delta=Y(t,z)-Y(\tau,w)$, $D=-\eta(\Delta,\Delta)/2$ and let $\tau$ be the retarded root. At $w=0$, $t-\tau\asymp r$, $|D_\tau|\asymp r$ by uniform proximity to the rest chart. The undifferentiated time integral with density $h$ is up to a constant $h(\tau)/|D_\tau|$, since the cone kernel is the forward part of $\delta(D)/(4\pi)$. The time component uses $h=-(a^0)'$. The spatial components differentiate this expression in $w^i$ at zero with $h=a^i$.

In detail $\tau_w=-D_w/D_\tau$ and the derivative of the denominator involves $D_{\tau w}+D_{\tau\tau}\tau_w$. Write $\tau=t-rs$ and divide $\Delta$ at $w=0$ by $r$. This gives
\[
 s\int_0^1 P_0(t-\theta r s)d\theta+
 P_i(t)n^i+\tfrac r2\Gamma^\mu_{ij}(t,0)P_\mu(t)n^in^j,\qquad n=z/r .
\]
The null equation for this expression has $s$ derivative separated from zero near its positive root (in the rest limit it is the derivative of $1-s^2$). Its derivatives through order two in $t,r,n,s$ are bounded. Implicit differentiation gives the same bounds for $s(t,r,n)$. In the preceding quotient formulas $D_w/r,D_\tau/r$ use this expression and $P$ at emission, while $D_{\tau w},D_{\tau\tau}$ use also $P'$ there. These quantities have two bounded derivatives and $|D_\tau/r|$ is separated from zero. Thus $\Phi$ is a sum of $r^{-1},r^{-2}$ times coefficients controlled through one derivative by $CM_a$ and two by $CM_a(1+d/\lambda)$. Only one spatial derivative occurs in the last bound of (3). There is no point mass in $\Phi$ itself, since differentiating a locally $O(r^{-1})$ potential once has a vanishing surface term of order $r$.

For rigor use smooth spatial mollifiers of radius $\delta$ on the sources throughout the energy argument. At fixed metric the flat responses and their needed derivatives converge away from the source line. In $r\le2\delta$ the bounds for $\partial\Phi_\delta,\partial_t\partial\Phi_\delta$ are $C_{\rm fixed}\delta^{-3}$. Indeed first do the preceding calculation at any shifted $w$ in the mollifier using $z-w$ as the separation. At fixed smooth metric the coefficient bounds hold with all fixed derivatives in the common translation variable. Integrate the resulting $|z-w|^{-2}$ bound, and for a spatial derivative keep $z-w$ fixed by change of variable, differentiating the smooth coefficients and the mollifier instead. This costs at most one $\delta^{-1}$. Outside $2\delta$ use the fixed-metric bounds with $|z-w|\gtrsim r$. By (2) the products $B\partial\Phi_\delta$ and their first time derivatives converge in spacetime $L^2$ and in $L^2$ on fixed slices, since $r^{-1}$ is locally square integrable in three dimensions. The limiting norm bounds come from (2)–(3), with uniform constants. No bound on a high derivative of the shifted chart survives this limit.

## Energy of the difference

Subtract the flat response from the true retarded response to the same smooth source density. The difference $U$ has zero past data and
\[
 \partial_\mu(A^{\mu\nu}\partial_\nu U)=\partial_\mu F^\mu,\qquad
 F^\mu=B^{\mu\nu}\partial_\nu\Phi_\delta .
\]
On a fixed bounded slab put
\[
 e(t)=\tfrac12\int(-A^{00}U_t^2+A^{ij}U_i U_j)\,dz .
\]
It controls the squared gradient by closeness to Minkowski. Multiply the equation by $-U_t$ and integrate. The two mixed principal terms combine to a spatial divergence plus terms with a differentiated coefficient. The pure terms give $e'$ up to the same lower terms, bounded by $Ce$. For the spatial forcing integrate once in space and then in time, yielding the endpoint $\int U_i F^i$ and the time integral of $-\int U_i \partial_t F^i$. There is no spatial boundary term, since both responses are supported away from the spatial boundary up to the slice considered. Cauchy–Schwarz and absorption of half the endpoint energy give
\[
 e(t)\le C\|F(t)\|_2^2+C\int_{t_0}^t(e(s)+\|\partial_s F(s)\|_2^2)\,ds.
\]
Integrating with an exponential factor bounds $\int e$ by $C\int(\|F\|_2^2+\|\partial_tF\|_2^2)$. The value of $U$ in slice $L^2$ is bounded by the integrated gradient norm since it starts at zero. Thus on a slice halfway across the gap the limsup of the $H^1$ norm of $U$ plus the $L^2$ norm of $U_t$ is at most
\[
 C M_a\,d^2(1+d/\lambda).
\]
Here (2)–(3) give this bound directly for $F,\partial_t F$ in the required norms. The advanced response to the later source satisfies the identical estimate backward.

To finish, pair the retarded and advanced solutions by the flux
\[
 \int A^{0\nu}(u\partial_\nu v-v\partial_\nu u)\,dz
\]
on this slice. Taking the divergence of the corresponding spacetime current cancels both gradient terms by symmetry. Integration from the slice to after the later source identifies this flux up to sign with the desired pairing, since the advanced solution vanishes at the top and the retarded solution is homogeneous above the slice. Above the separating slice it is enough that the advanced response has interior spatial support, since each current term contains that response or its derivative. The analogous flat flux vanishes for sufficiently small mollifiers by the explicit cone kernel and strict timelike separation. Both flat solutions have bounded slice norms $CM_a,CM_b$ by (3), as the slice cuts their supports at a positive distance from the sources. Subtract the fluxes, using (2) and the two energy estimates. Since $d^2(1+d/\lambda)$ is bounded, even the product of the two differences is admissible. This proves (1).

## From two tests to the far term in the inequality

In original coordinates let $T=\kappa\sqrt\lambda$ with fixed small $\kappa>0$. Suppose $q$ is supported on a time interval of length $O(T)$, with
\[
 |q^{(j)}|\le C T^{-1/2} T^{-j}\quad(0\le j\le2),
 \qquad |q'''|\le C T^{-1/2}\lambda^{-2}.
\]
Suppose $k$ has bounded derivatives through order two and third derivative $O(\lambda^{-1})$. For a fixed smooth even cutoff $\chi$ equal to one on $[-1,1]$ and zero outside $[-2,2]$, start at $d_0=c\lambda$, and telescope $1-\chi(x/d_0)$ in differences $\chi(x/(2d))-\chi(x/d)$ at $d=2^j d_0$. Stop when $\chi$ covers the support. Each difference divided by $x$ is $d^{-1}$ times a smooth scaled function supported in $1\le |x/d|\le4$.

Partition the two time axes smoothly into intervals of length at most $d/8$ (translate a fixed bump and divide by the positive sum). Only $O(1+T/d)$ pairs per scale contribute, with supports separated by a fixed fraction of $d$. In each scaled pair expand the smooth difference kernel without its $d^{-1}$ in a Fourier series on a larger fixed interval in the difference variable. Use a smooth cutoff before periodizing so it agrees on the whole pair. Repeated integration by parts gives coefficients bounded by $C_j(1+|n|)^{-j}$ for every $j$, uniformly. Fourier inversion follows by damping with $\rho^{|n|}$ and summing the geometric series to the mass-one Poisson kernel, then taking $\rho\uparrow1$. The two time factors now separate. Each test, including $q,k$ and partition, satisfies (1) with $M\le CT^{-1/2}(1+|n|)^3$, since $d^3/\lambda^2\le C d/\lambda$. Apply the real estimates separately to the real and imaginary parts. The polynomial losses sum absolutely.

Under scaling, the wave kernel contributes $d^{-2}$ (the divergence operator on densities scales by $d^2$), the two derivatives $d^{-2}$, the two time measures $d^2$ and the weight $d^{-1}$. Hence the bound per annulus is
\[
 C(1+T/d)T^{-1}d^{-3}\,d^2(1+d/\lambda)
 \le \frac{C}{\lambda d}
\]
for $c\lambda\le d\le C T$. The geometric sum is at most $2C/(c\lambda^2)$. This proves the required $O(\lambda^{-2})$ bound on the pairing of $(1-\chi(x/d_0))\Im F$ with $h/x$ in [SAMPLING.md](SAMPLING.md). It controls the **signed integral** and permits a much larger pointwise derivative of the commutator.

