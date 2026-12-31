# A two-component family and a logarithmic packet window

**Analytical proposal, supplementary only.** The arguments in this directory are conditional and await specialist review. They are outside the evidence for the simulated single band. The lettered tags refer to the equations local to these notes.

## Result and scope

Take the mass profile of [the angular note](angular.md), with the time coordinate normalized at infinity. Write $r_*=11/3$ and $\Lambda=s\Omega_*>0$ for the rate in (A11) there. The following is an analytical argument.

There is a sequence of **smooth, compactly supported, static spherical Einstein–Vlasov gases** converging to this cold cluster. Each has an open set of occupied radial momenta on $3\le r\le4$. On that annulus the width in orthonormal radial momentum is comparable to $\sigma_j\downarrow0$. For each sufficiently large $j$ there are smooth, odd, total-degree-two, exactly constrained initial data $U_j$ supported in this annulus, with a Hamiltonian particle shift, unit norm (S9) below and zero exterior radiation data. Their linearized solutions satisfy
\[
 \left\|e^{-\Lambda_j t} S_j(t) U_j-U_j\right\|_j
 \le C e^{Ct}\sigma_j^{1/4},
 \qquad \Lambda_j\longrightarrow\Lambda. \tag{S1}
\]
In particular there are constants $c_0,c_1>0$, independent of $j$, such that the metric curl **and** the radial-angular matter shear each satisfy
\[
 \|O_j S_j(t)U_j\|_{L^2(3\le r\le 4)}
 \ \ge\ c_0 e^{\Lambda_j t},
 \qquad 0\le t\le c_1\log(1/\sigma_j).
\]
Here the spatial measure for the two angular covectors is $dx\,d\omega$ in the actual background proper distance $x$, with the unit sphere fiber norm. Either output gives a uniform exponential lower bound with any fixed exponent below $\Lambda$ after discarding finitely many $j$.

The assertion concerns **linearized evolution in a displacement norm**. It leaves open the asymptotic spectrum at each fixed positive width, nonlinear stability of the smooth states, and norm estimates for perturbations with uniformly bounded phase density derivatives. The sequence uses an auxiliary interior component of vanishing mass. There is no prescribed rate for convergence of the entire star as a function of its annular velocity width.

## 1. Static equations and a small interior component

Use $z=\log r$ in the static construction, $u=m/r$, $\mu=\log\alpha$, $w=\mu_z$, $dx=dr/\sqrt{1-2u}$. Let $p=p_x$ be the orthonormal radial momentum, $a=L^2$ the squared angular momentum, $e=\sqrt{1+p^2+a/r^2}$ and $\mathcal H=\alpha e$. For a scalar phase density $f$ the equations needed are
\[
 d=m_r=4\pi^2\int e f\,dp\,da,\qquad
 \Pi=4\pi r^2 p_{\rm rad}=4\pi^2\int p^2 f/e\,dp\,da,\qquad
 w=\frac{u+\Pi}{1-2u}. \tag{S2}
\]
Indeed the orthonormal momentum measure after integrating the transverse angle is $\pi\,dp\,da/r^2$. The density in canonical coordinates multiplies the Liouville measure, equal to spatial volume times orthonormal momentum measure. The two equations for $m,\mu$ are the energy and radial Einstein equations. Densities depending on $(\mathcal H,a)$ are constant on the static geodesic flow. One may localize such a density in radius by cutting it off across an open vacuum neighborhood. No flux crosses this cutoff. The densities below are even in $p$, so the momentum equation holds. Stress conservation follows by integration of geodesic transport, and the contracted Bianchi identity then gives the tangential equation since $r_x>0$ away from the center.

A small seed supplies $u>0$ throughout the main shell construction. Here is a compact smooth realization which keeps matter uniformly away from the center. Set $b=1/8$, start with $\mu=0$ in the core and use
\[
 f_{\rm seed}=\frac{C_*}{\tau}\,
     \Phi\!\left(\frac{\log\mathcal H}{\tau^2},\frac a{\tau^2}\right)
\]
for a fixed smooth nonnegative compactly supported function vanishing unless its first argument is below $1$ and its second above $2b^2$. Take it strictly positive on $[0,1)\times(2b^2,3b^2)$, with smooth vanishing at the indicated cutoff faces. First take $C_*$ large and fixed, then $\tau>0$ small.

The support conditions imply vacuum for $r\le0.99b$ for small $\tau$, since $\mu\ge0$ and $\frac12\log(1+2\tau^2/0.99^2)>\tau^2$. On $[0.99b,5b]$ one has $p=O(\tau)$ and $a=O(\tau^2)$ wherever occupied. Thus $d=O(C_*\tau^2)$ and $\Pi=O(C_*\tau^4)$. Solving the smooth initial value equations (S2) continues through this interval, with $2u<1/2$ by these bounds. To see the shell ends there, set $N=m/\tau^2$, $U=\mu/\tau^2$. If $N(1.1b)\le 3b/2$, then throughout $[0.99b,1.1b]$
\[
 U(r)\le\frac32\left(\frac1{0.99}-\frac1{1.1}\right)+o(1).
\]
At $r=1.1b$ the sum of this upper bound without the remainder and $1/1.1^2$ equals $5/33+100/121=355/363<1$. Thus on a fixed interval just to the left of $1.1b$ there is a fixed positive-measure patch in $(p/\tau,a/\tau^2)$ near $(0,2b^2)$, strictly above the angular cutoff, where $\Phi$ is bounded below. This follows by the uniform small-$\tau$ expansion of the logarithm on that patch. The patch can be chosen independently of $C_*$, taking $\tau$ sufficiently small after fixing $C_*$. It gives $N_r\ge c C_*$ there with a fixed $c>0$, contradicting the assumed upper bound for large $C_*$. Consequently
\[
 U(5b)\ \ge\ (3/2)(1/1.1-1/5)=117/110>1 .
\]
Monotonicity precludes further seed matter. Its total mass $m_s$ is positive and $O(\tau^2)$. Also $\Pi_z=O(\tau^4)$ there, since $\partial_z\log\mathcal H=O(\tau^2)$ at fixed $p,a$ on the contributing set, so differentiating the first argument of $\Phi$ costs only a bounded factor. Smoothness across both vacuum regions follows from the flat cutoff. An additive constant in $\mu$ used to normalize the completed star is added also to the reference log energy in this distribution.

## 2. A self-consistent orbit-center integral

Work on $I=[z_a,z_b]=[\log(3/4),\log 6]$. For now fix a seed and a nonnegative $C^\infty$ function $d_0(r)$ compactly supported in $(1,5)$. Define the target
\[
 m_0(r)=m_s+\int_{3/4}^r d_0(R)\,dR,\quad
 u_0=m_0/r,\quad
 \ell_0=\frac{r^2u_0}{1-3u_0},\quad
 \ell_0'=\frac{r^2}{(1-3u_0)^2}\,[d_0+u_0(1-6u_0)]. \tag{S3}
\]
Primes in §§2–4 denote $z$ derivatives, with functions of $r$ composed with $r=e^z$. Assume $u_0<1/6$ on $I$. Thus $\min_I\ell_0'>0$ for this target. Constants in the fixed point argument may depend on it. Put
\[
 e_0^2=1+\ell_0/r^2,\quad k_0=\frac{r^2\ell_0'}{(r^2+\ell_0)^2},
 \qquad
 A_0(z)=\frac{d_0\sqrt{k_0}}{4\pi^2 e_0^2 I_\chi},\quad
 I_\chi=\int_{\mathbb R^2}\chi((t^2+v^2)/2)\,dt\,dv ,
\]
where $\chi(s)=\exp[-1/(1-s)]$ for $s<1$ and $0$ otherwise. This function decreases on $[0,1]$ and $\chi'^2/\chi$ is bounded there, interpreted as zero at the endpoint.

Given a positive increasing Lipschitz function $\ell$ close to $\ell_0$ with derivative bounded above and separated from zero a.e., define
\[
 \mu_z=\frac{\ell}{r^2+\ell},\quad
 V(z,a)=\mu(z)+\tfrac12\log(1+a/r^2),\quad
 D(z,y)=V(z,\ell(y))-V(y,\ell(y)).
\]
The additive constant in $\mu$ cancels. Differentiating at **fixed** $a=\ell(y)$ gives
\[
 D(z,y)=\int_y^z C(s,y)[\ell(s)-\ell(y)]\,ds,\qquad
 C(s,y)=\frac{e^{2s}}{(e^{2s}+\ell(s))(e^{2s}+\ell(y))}. \tag{S4}
\]
Both orientations give $D\asymp (z-y)^2$. Write
\[
 S(z,y,p)=\sigma^{-2}\left[D(z,y)
   +\tfrac12\log\left(1+\frac{p^2}{1+\ell(y)/r^2}\right)\right].
\]
The intended static density at $a=\ell(y)$ is
\[
 f=\frac{A_0(y)}{\sigma^2\ell'(y)}\,\chi(S(z,y,p)). \tag{S5}
\]
The bracket in $S$ is $\log\mathcal H-V(y,a)$, so (S5) uses conserved quantities. Extend by zero off the angular range and off $I$. For small $\sigma$ one has $|z-y|+|p|\le C\sigma$ everywhere on its support, giving a vacuum collar inside each endpoint of $I$. At a smooth fixed point all extensions are smooth because of these collars, the angular support of $A_0$ and the smooth energy cutoff.

For the iteration **integrate in $y$**. The derivative in the denominator of (S5) disappears exactly against $da$. Set
\[
 (d_\ell,\Pi_\ell)(z)=\frac{4\pi^2}{\sigma^2}
       \int_I\!\int_{\mathbb R} A_0(y)\,
           (e,p^2/e)\,\chi(S(z,y,p))\,dp\,dy,\qquad
 e=\sqrt{1+p^2+\ell(y)/r^2}. \tag{S6}
\]
Integrate $d_\ell$ in radius from the seed mass to get $m$, and put $u=m/r$. Return the function
\[
 \mathcal T\ell=\frac{r^2(u+\Pi_\ell)}{1-3u-\Pi_\ell}.
\]
At a fixed point this is exactly (S2) with the potential used to define (S5). Compatibility with the inner vacuum follows by matching the value of $\mu$ there. The outer region is Schwarzschild. Rescale time once to put $\alpha(\infty)=1$.

## 3. Fixed point with a vanishing density defect

We show that for every sufficiently small target tolerance and all sufficiently small $\sigma$ depending on that tolerance the iteration has a fixed point within the tolerance. Use $K\ge1$ and $h(z)=h_* e^{K(z-z_a)}$ with $\max h$ small. The closed convex set of functions in $C(I)$ with
\[
 \ell(z_a)=\ell_0(z_a),\qquad
 |(\ell-\ell_0)'|\le h\,\ell_0'\quad\text{a.e.}
\]
and Lipschitz regularity is compact by the integrated interval inequalities and equicontinuity. In particular $|\ell-\ell_0|\le C h/K$. Below $C$ may depend on the target, independently of large $K$, and $o_\sigma(1)$ is uniform on the set for fixed $K,h_*$. Support localization in (S6) gives
\[
 \|\Pi_\ell\|_\infty\le C\sigma^2,\qquad
 \|\Pi_\ell'\|_\infty\le C\sigma .
\]
For the latter bound differentiate at fixed $y,p$, using $|S_z|\le C/\sigma$ on the contributing set by (S4).

The key estimate is
\[
 |d_\ell(z)-d_0(z)|\le \tfrac35 h(z)d_0(z)+C h(z)/K+o_\sigma(1). \tag{S7}
\]
To see this, on $|y-z|+|p|\le C'\sigma$ the first term $D$ in $S$ is bounded above and below by $\frac12 k_0(z)(z-y)^2$ times $1\pm R$, with $R=h(z)+C h(z)/K+o_\sigma(1)$. Indeed in (S4) insert the integral of $\ell'$ between $y$ and $s$ and use the derivative band, the smoothness of $\ell_0'$ and the sup bound for $\ell-\ell_0$ in $C(s,y)$. The logarithmic term is $p^2/(2e_0(z)^2)$ times $1\pm R_p$ in the same inequality sense, with $R_p=C h(z)/K+o_\sigma(1)$. The prefactor $A_0(y)e$ differs from $A_0(z)e_0(z)$ by at most $C h(z)/K+o_\sigma(1)$. Choose the fixed $C'$ large enough to include the supports of both comparison ellipses and the actual kernel. Monotonicity of $\chi$ sandwiches the integral with frozen prefactor between
$d_0(z)(1\pm R)^{-1/2}(1\pm R_p)^{-1/2}$, by linear rescaling. If the ellipse meets an endpoint of $I$ the frozen prefactor is zero there. Using $|(1+t)^{-1/2}-1|\le(3/5)|t|$ for sufficiently small $|t|$ proves (S7), absorbing products involving $R_p$ in the other errors. This argument needs no continuity modulus of the trial derivatives.

Integration gives $|u-u_0|\le C h/K+o_\sigma(1)$ since $\int_{z_a}^z h\le h(z)/K$. The denominator of $\mathcal T$ is therefore separated from zero. By differentiation,
\[
 (\mathcal T\ell)'=\frac{r^2}{(1-3u)^2}
       [d_\ell+u(1-6u)]+O(\sigma).
\]
Using (S3), (S7) and $u_0(1-6u_0)>0$, the difference from $\ell_0'$ is bounded by
$(3/5)h\ell_0'+C h/K+o_\sigma(1)$. Choose $K$ so the middle error is at most $h\ell_0'/5$, then $h_*$ so $\max h$ is as small as desired, then $\sigma$ so the last error is at most $h\ell_0'/5$. The endpoint value is correct since there is vacuum there. This is a self-map, continuous in the uniform topology by (S4) and (S6). The compact convex fixed point theorem applies. Equivalently one can approximate the image by continuous convex combinations of finite nets and take limits of the finite-dimensional Brouwer fixed points.

At the fixed point (S6) gains a derivative in $z$ since dependence on the candidate at the evaluation point enters through $\mu$, an integral of a continuous function. Differentiation for each fixed $\sigma$ is over a compact momentum set. Iteration proves smoothness. Thus (S5) defines an actual smooth, finite-width stationary star. Equations (S7) and (S3) allow $\|d-d_0\|_\infty+\|\ell-\ell_0\|_{C^1}$ as small as desired on $I$.

## 4. Taking the cold limit and controlling radial derivatives

Choose $\tau_j\to0$ in §1. Take $d_{0,j}$ to be the derivative in radius of the desired cold mass profile on $(1,5)$ multiplied by smooth cutoffs between zero and one removing shrinking neighborhoods of the endpoints, with zero elsewhere. For large $j$, (S3) holds with $u_{0,j}<1/6$ by the strict maximum bound of the cold profile. Choose the fixed point accuracy in §3 tending to zero, then choose $\sigma_j\downarrow0$ sufficiently small. In addition require the support localization constant times $\sigma_j$ on $I$ to tend to zero, and the global bounds for $\Pi,\Pi'$ there to tend to zero. This is possible in the indicated order, even though the seed degenerates. The masses converge uniformly, the densities converge uniformly on compact subintervals of $(1,5)$, and the normalized lapses converge by integrating (S2) from infinity. The first and second proper derivatives of the metric coefficients also converge locally inside $(1,5)$ by (S2) and $r_{xx}=(u-d)/r$. All densities and metric coefficients through two proper derivatives needed in the evolution are uniformly bounded on the matter region, since the matter stays away from zero and $\Pi'$ is bounded. The center is vacuum with constant lapse. Outside a common compact region the Schwarzschild coefficients in spatial Cartesian coordinates $x n$ and the corresponding derivatives have uniform bounds. The spatial metrics are uniformly elliptic in these coordinates.

On any fixed closed subinterval of $(1,5)$ the localization estimate becomes $|z-y|+|p|\le C\sigma_j$ with a **uniform** constant, by (S3)–(S4) and convergence of $\ell,\ell'$. In particular
\[
 |p|+|L-\sqrt{\ell(z)}|\le C\sigma_j,\qquad
 \rho=d/(4\pi r^2),\qquad \Pi=O(\sigma_j^2),\quad \Pi'=O(\sigma_j). \tag{S8}
\]
Conversely $|p|+|z-y|<c\sigma_j$ lies in the positivity region on $[3,4]$ for small fixed $c>0$. At each radius the transverse direction is uniform. Thus the number measure tends there to $r^2(\rho_{\rm cold}/e_{\rm cold})\,dx\,d\omega\,d\theta/(2\pi)$ on the circular graph. Uniform boundedness of the spatial densities, the vanishing mass of the seed and shrinking edge neighborhoods give weak convergence on the entire phase space, identifying the radii by $r$. In particular this limit preserves the cold outer density jump only in the sense of a limit of smooth profiles.

**Local Lipschitz bound.** To freeze the packet coefficients at a point with an error controlled by $\sigma_j$ alone, we prove $|d'|\le C$ on $[3,4]$. In this argument and below omit the index $j$ when it causes no ambiguity. Start on a slightly larger closed interval strictly inside $(1,5)$. The crude estimates by differentiation at fixed $y,p$ are $|d'|\le C/\sigma$ and $|\Pi''|\le C$. Indeed $S_z=O(\sigma^{-1})$ and $S_{zz}=O(\sigma^{-2})$ on the contributing set since $\ell'$ is bounded. Differentiating the fixed point identity twice gives
\[
 \ell''=\left(\frac{r^2}{(1-3u)^2}+O(\sigma^2)\right)d'+O(1).
\]
Here $u'=d-u$ and the remainder is uniform from the estimates on $\Pi$ and its first two derivatives.

Now change variables to $y=z+\sigma t,\ p=\sigma v$ in (S6). Integration is over a fixed bounded set in $t,v$ after enlarging it once, as long as $z$ stays in the indicated interior. The potential contribution becomes
\[
 \frac{D}{\sigma^2}=t^2\int_0^1\!\!\int_0^1
    b_1 C(s,y)\,\ell'(y+b_2(s-y))\,db_2\,db_1,
 \qquad s=y+b_1(z-y).
\]
When differentiating at fixed $t,v$, each moving position in the integrand has derivative one. Derivatives of coefficients, of $A_0$, and of the scaled radial logarithm are uniformly bounded. The only possible large factor is $\ell''$ from the displayed integral. In absolute value its multiplier after integration is bounded by
\[
 4\pi^2\!\int\! A_0(y)e|\chi'(S)|\, t^2
       \int_0^1 b_1 C(s,y)\,db_1\,dt\,dv
     =\frac{d_{\rm c}(z)}{2\ell_{\rm c}'(z)}+o(1).
\]
Subscript $\rm c$ denotes the limiting cold profile. The limit is uniform by the $C^1$ convergence of $\ell$ on this larger interval, including in the formula for $D/\sigma^2$. After the same rescaling as in (S7) use
$\int T^2|\chi'((T^2+V^2)/2)|\,dT\,dV=I_\chi$ by integration by parts. Multiplication by the maximal coefficient of $d'$ within $C\sigma$ of $z$ therefore has limit
\[
 \frac{d_{\rm c}}{2[d_{\rm c}+u_{\rm c}(1-6u_{\rm c})]}\le\frac12.
\]
It follows that $|d'(z)|\le C+\frac34\sup_{|z'-z|\le C\sigma}|d'(z')|$ for large $j$. Iterate over nested intervals enlarged by $C\sigma$ each time, stopping before leaving the larger interior interval. A number of steps comparable to $1/\sigma$ kills the crude $C/\sigma$ bound. This proves uniform boundedness of $d'$ and $\ell''$ on $[3,4]$. The argument uses a buffer inside $(1,5)$, hence also works on a slightly larger interval.

## 5. A width-independent linear energy estimate

Use the canonical displacement, weak stress and harmonic reduction (A1)–(A3) of [the angular note](angular.md), now evaluated throughout the smooth gas with invariant number measure $dN=f\,d^3q\,d^3p_{\rm can}$. Set the number variation to zero. The material derivative is the full $\partial_t+X_{\mathcal H}\cdot\partial_{q,p}$ on component functions. In particular with $X=Y^x$ the radial position shift, the material velocity in $x$ is $\alpha\beta$ with $\beta=p/e$. Use Cartesian metric components in $x n$, trace reversal $H$, $V^0=\alpha^{-1}H_t$, $W_i^0=\partial_i H$, and the norm
\[
 \|U\|_j^2=\|H\|_{H^1}^2+\|V^0\|_{L^2}^2+\int|Y|^2\,dN . \tag{S9}
\]
Take a fixed smooth bundle norm in ambient canonical phase coordinates, uniformly equivalent on the compact occupied sets. Restrict to odd total degree two and the closure of Hamiltonian shifts. The energy estimate below holds also without the Hamiltonian restriction at this degree.

Write $K=p^\sharp/e$ for the normalized spacetime momentum. For scalar multipliers $a_1$ define the tensor moment
\[
 M(a_1)=16\pi\int a_1 e\,K_\mu K_\nu X\, f\,d^3p_{\rm orth},\qquad F=M(1)/(16\pi).
\]
Thus $\delta T=-\partial_x F+T_{\rm reg}$ with changes of volume factors included in $T_{\rm reg}$. Indeed the radial derivative on a test field in the pushforward acts by $X\partial_x$ and other spatial derivatives there are angular. The operator into $L^2$ given by $T_{\rm reg}$ is uniformly bounded in (S9). This follows by the bounded metric jets, the uniform spatial number density bound and Cauchy–Schwarz. Derivatives of angular moments are bounded at fixed total degree. One can first integrate to a tensor field on the sphere and then differentiate its finite harmonic expansion. This avoids momentum chart derivatives at small angular momentum. The same reasoning controls evaluation of metric fields and first derivatives in particle $L^2$. In particular the coefficients in the homogeneous particle tangent equation are uniformly bounded, using ambient smooth coordinates.

The uncanceled term $\partial_t F$ in the cold energy variables now contains a radial derivative. For any of the smooth functions $a_1(\beta)$ used below, transport of the invariant measure gives
\[
 \partial_t M(a_1)=-\partial_x(\alpha M(\beta a_1))+R(a_1),\qquad
 \|R(a_1)\|_2\le C\|U\|_j . \tag{S10}
\]
To obtain this identity, test the moment against a compactly supported tensor, apply the full material derivative under the invariant integral and move the radial derivative of the test field outside. Differentiating the moment weight along a background orbit costs only bounded coefficients. The material derivative of $X$ is supplied by (A1). Angular fluxes and the spatial volume correction are bounded as above. No derivative of the concentration profile $f$ occurs. A kinetic equation error adds its bounded moment to $R$.

The replacement first-order variables are
\[
 c=(1-\beta^2)^{-1},\qquad
 W_i=W_i^0-n_i M(c),\qquad V=V^0+M(\beta c). \tag{S11}
\]
They give a uniformly equivalent product norm including $H,Y$ since $|\beta|$ is uniformly below one. In Cartesian coordinates the principal wave terms are
\[
 \partial_t W_i^0=\partial_i(\alpha V^0),\qquad
 \partial_t V^0=\alpha\gamma^{ik}\partial_i W_k^0-\alpha\partial_x M(1)
           +\text{bounded terms}.
\]
In the first equation the radial derivative of $-\alpha M(\beta c)$ cancels by (S10). In the second the total radial derivative coefficient is $c-1-\beta^2c=0$ since $\gamma^{ik}n_k=n_i$. Derivatives of $n_i$ occur only away from the origin. Angular derivatives on the moments in these cancellations are bounded. Hence the transformed equations have the symmetric wave principal part for $(V,W)$, $H_t=\alpha(V-M(\beta c))$, and the transport principal part for $Y$, coupled by uniformly bounded terms. The identity defining $W$ propagates by construction.

The wave symmetrizer weights $W$ by $\gamma^{ik}$ and $V$ by the identity. The coefficients have uniform Lipschitz and ellipticity bounds, so the [symmetric system energy theorem, Métivier, Chapter 4](https://www.math.u-bordeaux.fr/~gmetivie/NotesPisaChap4.pdf#page=1) gives a uniform exponential bound on the principal group. The particle principal flow is pullback by a measure-preserving flow on compact support. Choosing different smooth frames adds bounded zeroth order terms. Both principal flows commute with rotations and parity. Duhamel iteration gives the bound $C e^{C|t|}$ for the whole reduced evolution and the corresponding integral estimate for forcing. A residual in the second-order wave equation costs its spatial $L^2$ norm, and a residual in the kinetic equation costs its particle $L^2$ norm, provided the trial wave velocities represent actual time derivatives. This follows also directly from (S10)–(S11).

For each smooth background the harmonic and Einstein constraints propagate by the varied geodesic conservation law, linearized Bianchi identity and the homogeneous wave equation for the gauge divergence, as in the angular note §3. For smooth data this uses ordinary wave uniqueness. Smooth evolution at each fixed $j$ follows as well by commuting spatial and phase derivatives with the transformed system. To see the regularity argument without dividing by the phase weight, for fixed $j$ one can extend the particle equation to a compact neighborhood in phase space with smooth cutoffs equal to one on the invariant support. Work with unweighted Sobolev norms there, with the cutoffs also on the metric forcing. All moment operators now use smooth compact densities. Angular derivatives of moments are bounded at fixed total degree, including after radial differentiation. Spatial derivatives of moment integrals cost at most the same number of phase derivatives. Transport commutators and derivative bounds for the coefficients may depend on $j$ in these auxiliary norms. Restriction back to the support agrees by energy uniqueness. Finally, the canonical subspace is invariant since the homogeneous tangent equation pushes vector fields forward by a Hamiltonian flow, and metric forcing is a Hamiltonian vector field. This holds in the energy closure by approximation.

## 6. The packet on the occupied phase set

Freeze at $x_*=x_j(r_*)$, and in this paragraph use $u,d,\alpha$ at that radius in the $j$th star. Set
\[
 \widehat w=\frac{u}{1-2u},\quad
 \widehat e=(1-\widehat w)^{-1/2},\quad
 \widehat A=\alpha/\widehat e,\quad
 \widehat\Omega=\alpha\sqrt{\widehat w}/r_*,\quad
 b_*=1-6u+d/u+2d,\quad c_*=1-6u+d/u-d\widehat w/2 .
\]
The offsets $b_*-1,c_*-1$ tend to $3/16,-1/128$. For large $j$ let $s_j>0$ solve
\[
 (s_j^2+b_*-1)(s_j^2+c_*-1)+4s_j^2=0,\qquad
 \Lambda_j=s_j\widehat\Omega.
\]
There is a unique such root because the quadratic in $s_j^2$ is strictly increasing on the nonnegative axis with negative constant term. Use the actual background $\mathcal H_{Lx}$ at $x_*,p=0,L=\sqrt{\ell(z_*)}$, denoted by $B_*$. The replacement of the true $w$ by $\widehat w$ costs $O(\sigma^2)$ and the replacement of $w_z$ by $(d-u)/(1-2u)^2$ costs $O(\sigma)$ by (S8).

As in (A12) use a fixed real nonzero trace-free symmetric Cartesian tensor $T$, $D=T(n,n\times l)$, $E=T(l,n\times l)$ and $JD=E,JE=-D$. Here $l$ is the transverse unit direction, unambiguous in the packet annulus. Take $\varphi_\eta(x)=\eta^{-1/2}\varphi((x-x_*)/\eta)$ with $\varphi$ real, smooth, supported inside $(-1,1)$, of unit $L^2$ norm. Set
\[
 \eta=\sqrt{\sigma},\qquad X=\varphi_\eta[2s_jD+(s_j^2+b_*-1)E],\quad
 P_0=\widehat A^{-1}(\Lambda_j+\widehat\Omega J)X,\qquad
 Z=(\Lambda_j+\widehat\Omega J)^{-1} B_*X .
\]
The leading angular shift is the phase translation $Z X_L$ on angular phase space. To realize a Hamiltonian shift set $L_c(x)=\sqrt{\ell(\log r(x))}$ and use the generator
\[
 G=g+pX+(L-L_c) Z,\qquad
 g(x)=\vartheta(x)\int_{x_{\rm left}}^x[(\partial_x L_c)Z-P_0](y)\,dy . \tag{S12}
\]
Use a smooth cutoff $\vartheta$ equal to one around the packet and supported in a fixed slightly larger interval inside the annulus. Additional phase cutoffs can be one on all relevant occupied momenta and avoid $L=0$. All such supports have room for a fixed number of larger nested cutoffs inside $3<r<4$. Let $Y=X_G$ on the gas.

The radial shift is exactly $X$, since the phase cutoffs are constant in a neighborhood of the occupied momenta on the radial support of (S12). The radial momentum component is
\[
 Y^{p}=P_0-p\,\partial_x X-(L-L_c)\partial_x Z
   -\vartheta'\int_{x_{\rm left}}^x[(\partial_x L_c)Z-P_0](y)\,dy ,
\]
where $\vartheta'$ denotes $x$ differentiation. Thus $\|Y^p-P_0\|_{L^2(dN)}\le C(\sqrt\eta+\sigma/\eta)$. Writing $X^{\rm ang}$ for the angular Hamiltonian vector field at fixed $x,p$, the angular components are
\[
 Y^{\rm ang}=Z X_L+X^{\rm ang}_g+pX^{\rm ang}_X+(L-L_c)X^{\rm ang}_Z .
\]
The last three terms together cost $O(\sqrt\eta+\sigma)$ in the same norm. All these bounds hold for the required angular derivatives as well, using bounded angular harmonics on this compact phase set.

**Moving characteristics.** The material derivative on the scalar packet functions has the angular part $\alpha L J/(e r^2)$ and the radial part
\[
 \alpha\beta\,\partial_x-\mathcal H_x\,\partial_p
 \qquad\text{at fixed angular covectors}.
\]
Both radial coefficients are $O(\sigma)$ on the occupied part of the annulus. For the second this follows from $\mathcal H_x=0$ at $p=0,L=L_c$ by the fixed point relation. Applying the radial part to $Y$ costs
\[
 C(\sigma/\eta+\sigma^2/\eta^2+\sigma)
 \quad\text{in }L^2(dN). \tag{S13}
\]
Indeed $\partial_p$ costs at most $C(1+\eta^{-1})$ in that norm. The $x$ derivative costs $C(1+\eta^{-1}+\sigma\eta^{-2})$ from the displayed $Y^p$, including differentiation of $L_c$, with the same bound on the other components. The cutoff derivative is disjoint from the packet. This controls the derivative **on the actual moving radial trajectories**. Taking $\sigma$ small while allowing $\eta\ll\sigma$ would invalidate this estimate.

## 7. Metric response, exact constraints and evolution

Use the exponential trial history with rate $\Lambda_j$ and shift $Y$ from (S12). For this history the projected reduced metric equation takes the form
\[
 H''-16\pi F'+B_1H'+B_0H+B_2Y=0
\]
where primes now denote $x$ derivatives, $F$ is the **actual** smooth moment of §5, and $B_2$ includes momentum integration. This follows by isolating the derivative on the test in the stress rule, as in (A14). The coefficients are uniformly bounded in the norms of §5. In particular $B_2Y$ is bounded in $L^2$ and has $L^1(dx)$ norm $O(\sqrt\eta)$ in angular coefficients by the packet support and the small tails in (S12). The corresponding bounds hold for $F$. No estimate on $F'$ is needed. With $I_1,I_2$ primitives from the left cut off smoothly on successively larger intervals, choose
\[
 W_{\rm corr}=-I_1(B_1\,16\pi F+B_2Y),\qquad
 H=I_2(16\pi F+W_{\rm corr}),\qquad H_t=\Lambda_j H .
\]
Each cutoff derivative acts on a constant primitive beyond the support, hence costs at most the $L^1$ norm of the integrand even in $H^1$ for the derivative error. Thus $H,H_t=O_{L^2}(\sqrt\eta)$ and
\[
 H'=16\pi F+O_{L^2}(\sqrt\eta).
\]
Differentiating again cancels the leading derivative and both order-one terms, leaving an $O_{L^2}(\sqrt\eta)$ wave residual.

For clarity, the kinetic residual uses the following replacements on the packet. Freeze the coefficients of the particle equation $dX_{\mathcal H}Y+X_k$ and of angular transport at the circular orbit of the preceding section. Their errors on the leading profiles are $O(\eta+\sigma)$ in particle $L^2$, by (S8), the local bound for $d'$ and the bound on $\Pi'$. In particular the radial Hessian at fixed $L$ obeys
\[
 \widehat A\,\mathcal H_{xx}
 =\widehat\Omega^2(1-6u+d/u)+O(\eta+\sigma)
\]
there, from differentiating
$\mathcal H_x=\mathcal H(r_x/r)[w-L^2/(r^2(1+p^2)+L^2)]$.
In the metric force the terms without radial derivatives are $O(\sqrt\eta)$. Only the radial momentum equation retains $\alpha e\, h'(K,K)/2$ where $h$ is the trace reversal of $H$. In the moment $F$, replace $K$ by its circular value and $\int ef\,d^3p_{\rm orth}$ by the frozen $\rho$ to the same $O(\eta+\sigma)$ accuracy on $X$. The direction average is exactly uniform. After trace reversal, contraction and multiplication by $\widehat A$, the response is
\[
 4\pi\alpha^2\rho\,
 \left\langle
 (1+2\widehat w-4\widehat w\cos\theta+\widehat w^2\cos 2\theta)X'
 \right\rangle
\]
at leading order, with $X'$ here the value at the other direction. This follows from $2[(1-\widehat w\cos\theta)^2-(1-\widehat w)^2/2]$. It supplies the two corrections $+2d,-d\widehat w/2$ on the stiffness side in frequency units.

For the phase equation write the angular geodesic vector field as $\omega X_L$, with $\omega=\mathcal H_L$. The vector field $X_L$ is independent of $x,p$ and $X_L\omega=0$ at every occupied phase point in the annulus. When (A1) acts on the leading shift $(X,P_0,Z X_L)$ the two terms $Z\omega\,dX_L[X_L]$ on opposite sides cancel exactly. The angular source remaining from homogeneous tangent evolution is
$(\omega_x X+\omega_p P_0) X_L$. Here $\omega_p=O(\sigma)$, while $\omega_x=B_*+O(\eta+\sigma)$ on the packet. Thus the phase equation has leading source $B_*X$ even though the characteristics move radially. The three resulting frozen equations are precisely those solved by $X,P_0,Z$. Together with (S12)–(S13), the total kinetic residual is bounded by
\[
 C(\sqrt\eta+\sigma/\eta+\sigma^2/\eta^2)=O(\sigma^{1/4})
\]
at time zero, multiplied by $e^{\Lambda_j t}$ along the trial history.

**Initial correction.** The exact momentum projection on a static slice uses canonical $p_A$ times number per spatial volume. Thus
\[
 \delta j_A=-r^{-2}\partial_x(r^2 j_A^X)+j_A^{\rm lo},
 \qquad j_A^X=\int p_A X f\,d^3p_{\rm orth}=-F_{tA}/\alpha.
\]
The remaining terms are angular derivatives of moments and angular covector shifts, with $L^1(dx)$ norm $O(\sqrt\eta)$. The trace variation of spatial volume is zero. In odd degree two the other Einstein constraints vanish by parity. Write $k^s$ for the varied extrinsic curvature with convention $(D_i h_{tj}+D_j h_{ti}-\partial_t h_{ij})/(2\alpha)$. For the trial history $k^s_{AB}=O_{L^2}(\sqrt\eta)$ and $k^s_{xA}=-8\pi j_A^X+O_{L^2}(\sqrt\eta)$. Choose a compact bump correction of size $O(\sqrt\eta)$ to $k^s_{AB}$ so that the integral of $8\pi r^2 j_A^{\rm lo}-\mathring D^B k^s_{BA}$ is zero. This uses the inverse $-\mathring D_{(B}Z_{A)}/2$ for the sphere divergence on an axial degree-two vector $Z_A$. Then put
\[
 k^s_{xA}=-8\pi j_A^X+
 r^{-2}\int_{x_{\rm left}}^x
          (8\pi r^2 j_A^{\rm lo}-\mathring D^B k^s_{BA})(y)\,dy.
\]
This imposes the full momentum constraint. Recover the spatial metric velocities from $k^s$. The derivative terms in the harmonic gauge equation $C_A=0$ are
$-\alpha^{-2}\partial_t h_{tA}+\partial_x h_{xA}+r^{-2}\mathring D^B h_{BA}$. For this trial shift
\[
 F_{xA}=\int \frac{p\,p_A}{e}X f\,d^3p_{\rm orth}=0
\]
exactly, since $X$ is independent of $p$ and the background is even in $p$. Thus $\partial_x h_{xA}=O_{L^2}(\sqrt\eta)$ and solving for $\partial_t h_{tA}$ costs another $O_{L^2}(\sqrt\eta)$ correction. The data are smooth, compactly supported and constrained. Their norms are bounded above and separated from zero by the particle component $X$ and the positive annular density.

Apply the energy estimate of §5 to the difference between the corrected exact evolution and the exponential trial history, charging the correction only in the initial energy. The first-order forcing is bounded by $C e^{\Lambda_j t}\sigma_j^{1/4}$, and the difference between the trial datum and the corrected datum has norm $O(\sigma_j^{1/4})$. Division by $e^{\Lambda_j t}$, enlargement of the uniform exponential constant and normalization of the corrected data prove (S1).

## 8. Two uniform observable estimates

Use the actual tangential pressure $p_T$ of the smooth star. The signals are
\[
 \mathscr Z_A=\partial_x(h_{tA}/r^2)-\partial_t(h_{xA}/r^2),
 \qquad
 \mathscr Q_A=\delta T_{xA}-p_T h_{xA}.
\]
Odd coordinate changes are tangential. They add a gradient to $h_{aA}/r^2$, $a=t,x$, and the $xA$ Lie derivatives of the background stress and metric differ by the multiplier $p_T$. Hence both signals are gauge invariant here, including when $p_{\rm rad}>0$. The metric curl is bounded uniformly into the stated annular $L^2$ space by (S9).

The shear at positive width requires more care. For an arbitrary shift the stress includes $-\partial_x F_{xA}$, which need not be bounded into $L^2$ from (S9). For a smooth Hamiltonian shift, Liouville divergence is zero, so the phase variation in canonical coordinates is
$\delta f=-df[Y]$. On the specified annulus we have
\[
 \sup_{x,n}\int_{\{f>0\}} p^2\,\frac{|df|^2}{f}\,d^3p_{\rm orth}\ \le C . \tag{S14}
\]
To prove this use bounded regular phase charts near the circular graph and $a=\ell(y)$, $y=\ell^{-1}(a)$. The factor $A_0(y)/\ell'(y)$ in (S5) and its inverse are uniformly bounded there, as are its first derivatives by §4. The phase derivatives of $S$ are $O(1/\sigma)$ on the support. Indeed the radial derivative at fixed $a,p$ has this bound by (S4), the momentum derivative in $p$ has it by (S8), and differentiating the reference $V(y,a)$ in $a$ introduces no center-motion term since $V_z(y,a)=0$. The difference of the two remaining angular-momentum derivatives of log energy is $O(\sigma)$ before division by $\sigma^2$. Angular chart changes have bounded derivatives on this region. By $\chi'^2/\chi\le C$ it follows that $|df|^2/f\le C\sigma^{-4}$ on the support. Its momentum volume is $O(\sigma^2)$ and $p^2=O(\sigma^2)$, proving (S14). The stress weight on $\delta f$ is $p p_A/e$. Cauchy–Schwarz with (S14), followed by spatial integration, gives a uniform shear bound in (S9), including the bounded metric variation of the weight. Density of the Hamiltonian shifts in the specified closure extends this estimate. The pushforward and density formulas agree there as distributions by testing with smooth functions.

For the initial trial data one can directly use the pushforward rule instead. The radial test derivative term in $\delta T_{xA}$ vanishes by parity in $p$. The radial momentum derivative of $p p_A/e$ is $(1-p^2/e^2)p_A/e$. The remaining angular and radial coefficient variations carry a factor $p$, or are bounded by the small undifferentiated metric. Thus the two initial signals, before common normalization, are
\[
 \begin{split}
 \mathscr Z_A&=-16\pi\alpha\rho\frac{\sqrt{\widehat w}}{r_*}
                      \langle l_A X\rangle+o_{L^2}(1),\\
 \mathscr Q_A&=\rho\frac{r_*\sqrt{\widehat w}}{\widehat e}
                      \langle l_A P_0\rangle+o_{L^2}(1),
 \end{split}
\]
with coefficients frozen at $r_*$. The initial velocity corrections preserve these estimates. Since $\langle l E\rangle=0$ and $\langle l D\rangle=(Tn\times n)/2$ is nonzero as an angular field, both leading terms have norms bounded below. For the shear the $D$ coefficient in $P_0/\varphi_\eta$ is $(\widehat\Omega/\widehat A)(s_j^2-b_*+1)$, with nonzero limit by the cold determinant. Both observable norms now have the lower bounds at the start of this note by (S1), choosing $C c_1<1/4$ in that estimate.

## 9. Ways the argument could fail outside this setting

* Convolving the cold distribution at fixed metric need not yield stationarity. Here the log-energy cutoff is centered in the metric returned by the fixed point. The cancellation of $\ell'$ in the number integral is essential to the derivative band estimate.
* Losing the positive gap of $\ell'_0$ at the inner edge spoils the construction with a single set of global constants. The order of choices in §4 is essential. The local derivative bound giving logarithmic times uses a buffer around the measurement annulus.
* Applying the cold wave variables at positive width leaves the derivative of a flux in (S10). Reversing the sign of the correction in $V$ adds the two fluxes in the $W$ equation. The factors in (S11) cancel them before any energy estimate.
* Treating shear as a bounded map on all displacement fields would miss a derivative. The canonical restriction and (S14) are used on the exact solution and on the comparison data. No uniform bound on the ordinary phase gradient of the density is asserted.
* The growing packets have narrowing supports in a sequence of different evolutions. The proof gives no isolated spectral zero for a smooth star, no sharp velocity threshold, and no control of the same datum past the stated time. The estimates are analytical and independent of finite-dimensional spectral truncations.

## 10. Packets at the upper edge of the cold spectrum

By [the stationary point calculation](../../cold/edge.py) there is a maximizing radius $r_c$ strictly inside $(3,4)$. Fix any one, with no numerical choice of the maximizer needed. The same stationary sequence works. Center (S12) at $x_j(r_c)$ and use all the starred background coefficients there. The zero-pressure offsets in §6 now tend to $b(r_c)-1>0$ and $c(r_c)-1<0$. These signs follow from a positive rate and $b>c$. The root is simple, and for $z=s^2$ at this radius
\[
 0<z=\frac{(b-1)(1-c)}{z+b+c+2}<b-1 .
\]
The two signal coefficients therefore have nonzero limits here too. The closed annulus still supplies a buffer for the nested cutoffs. The estimates in §§4–8 apply with constants for this fixed point, giving (S1) with $\Lambda_j\to\Lambda_c$. In particular **every fixed exponent below $\Lambda_c$ and above zero** is attained as a uniform lower bound on both observables through $c_1\log(1/\sigma_j)$ for all sufficiently large $j$. Replacing $\Lambda_j$ by $\Lambda_c$ directly in the rescaling would require a rate of convergence relative to this time interval, which the diagonal construction does not prescribe.

If a star is desired for every sufficiently small width, choose the fixed targets and tolerances in §4 by index $j$. The bounds there hold for all sufficiently small $\sigma$ at each index. Decrease the width ceilings $\sigma_j$ successively to zero and choose a fixed point at target $j$ for each $\sigma_{j+1}<\sigma\le\sigma_j$. This extends the conclusion to a family with no asserted continuity of the selection in $\sigma$.
