> This original proof supplies the exact initial data, local Cauchy arguments and protected regions. See [the extended continuation](../CENTER.md) for what happens beyond the triangle.

# What a regular classical seed can reach

**A protected expanding areal band is impossible in the future Cauchy development of strictly untrapped centered classical scalar data.** The obstruction is local along one radial null family and requires no past completeness. It rules out the proposed two-sided inflation threshold in that data class. Below, an independent sharp threshold controls trapped-sphere formation *before signals from a transition layer can arrive*. At the threshold the central observer still reaches a curvature singularity. Throughout, trapping refers to symmetry spheres. A second example has a trapped exterior sphere and a simultaneously expanding false-vacuum center.

Use lengths in units of $H_f^{-1}$, signature $-+++$, $\psi=\sqrt{4\pi G}\phi$ and $V=8\pi G U(\phi)/H_f^2$ for canonical potential $U$. The equations in these units are
\[
 \operatorname{Ric}_{ij}=2\psi_i\psi_j+Vg_{ij},\qquad \Box_g\psi=V'(\psi)/2.
\]
These follow by varying the scalar density $-|d\phi|^2/2-U$ in the metric and field, integrating the field derivative once by parts and trace reversing Einstein's equation. Quantum stress and gravitational corrections are absent from this classical test.

## A sign that cannot reverse

Assume a regular spherical future Cauchy region with one center, one asymptotically flat end and ordered radial null families. More explicitly, on the two-dimensional quotient use conformal coordinates $(t,x)$ with initial line $t=0$, center $x=0$, radial speeds $\pm1$ and every backward characteristic triangle to the initial line present. Reflect at the regular axis, with signed $x$ and signed odd radius $R$, to describe triangles crossing it. The physical radius is positive for $x>0$. These conditions hold for the developments constructed below. In a smooth ordered polar Cauchy splitting with regular axis they follow by labeling the two families by initial signed proper distance $x-t,x+t$. Indeed the radial ODE flows preserve order, their label derivatives being exponentials of integrals of the velocity derivative with a sign. Opposite null families cross transversely and at most once in the signed quotient. In tracing a triangle back to the initial slice each intermediate ray intersects the other family by the intermediate value property between its two edges. Reflection is smooth in regular coordinates along a diameter through the center. Only the initial slice must be Cauchy for this labeling.

Write $g=b+R^2\gamma$, with unit round metric $\gamma$. The extra mixed connection coefficients are $\Gamma^a_{AB}=-R\nabla^a R\,\gamma_{AB}$ and $\Gamma^A_{bB}=R_b\delta^A_B/R$. Inserting these in the curvature commutator gives base and unit angular Ricci components
\[
 \operatorname{Ric}_{ab}=\operatorname{Ric}^b_{ab}-2(\operatorname{Hess}_{b} R)_{ab}/R,
 \qquad \operatorname{Ric}_{\hat\theta\hat\theta}
 =(1-|dR|_b^2-R\Box_b R)/R^2.
\]
Here the sphere contributes one from $-(\sin\theta)''/\sin\theta$, and the two-dimensional base Ricci tensor is proportional to $b$ since there is just one independent curvature component. For an affine radial null vector $k$ this yields
\[
 \frac{d^2R}{ds^2}=-R(k\psi)^2\le0. \tag{1}
\]
The same sign holds for total null convergence. On a strictly untrapped connected initial slice the inward future derivative is negative near the center and can never change sign there, since its product with the outward one is negative. From any future point off the center, the inward null family traced backward meets the initial slice without meeting the center. Equation (1) keeps its future derivative strictly negative. In contrast, a future expanding areal band with timelike radius gradient has both derivatives positive. Exterior trapping cannot remove the contradiction. A regular-center observer with temporarily increasing spatial scale need not belong to such a band.

**Escape test.** If the sphere $S$ is future trapped, every point $p\in J^+(S)$ satisfies $R(p)\le R(S)$. Indeed $x_p-t_p\le x_S-t_S$ and $x_p+t_p\ge x_S+t_S$. On the backward inward ray from $p$ take the intersection $q$ with the outward future ray from $S$. Its two labels are $x_S-t_S,x_p+t_p$, so it lies in the triangle and stays off the center. Along $Sq$ the initial negative outward derivative stays negative by (1). Along $qp$ use the inward sign. The center case follows directly. Thus no signal from $S$ escapes to arbitrarily large physical radius. In addition, the outward affine ray must end within $R(S)/|kR(S)|$ of its start since a future outward ray cannot meet the axis. These conclusions use neither monotonicity of $R$ along later spatial slices nor cosmic censorship. The exterior below has actual outgoing escape rays. Relative to that end the trapped sphere is in the black-hole region.

## A smooth family with exact constraints

Take $\Delta=1/512$, $\delta=1/40$ and let $S_0(z)$ be the primitive from $-\infty$ to $z$ of
\[
 p(y)=\begin{cases}\exp[-1/(y(1-y))]&0<y<1,\\0&\text{otherwise},\end{cases}
\]
divided by $\int p$. All endpoint derivatives vanish by exponential decay. Its derivative is bounded by $2e^{4/3}<8$ using the middle half interval to bound the denominator below. Set $V(\psi)=3S_0(2\psi/\Delta)$. The false plateau is exactly flat for $\psi\ge\Delta/2$ and the vacuum exterior has $\psi=0$. No metastable barrier or reheating law is assumed.

Use areal initial coordinate $r$, spatial metric $dr^2/A+r^2\gamma$, future normal $n$, $v=nR$, $\Pi=n\psi$, and expansion tensor $K=\mathcal L_n g_{\rm space}/2$ with eigenvalues $k,v/r,v/r$. Define $\mu=r(1+v^2-A)$. The two constraints reduce to
\[
 k=v'+r\Pi\psi',\qquad
 \mu'=r^2\big[\Pi^2+A(\psi')^2+V-2v\Pi\psi'\big],\qquad
 A=1+v^2-\mu/r. \tag{2}
\]
In fact the normal-radial Ricci component is $2(k-v')/r$ from the Hessian above. For the other constraint the spatial sectional curvatures are $-A'/(2r)$ twice and $(1-A)/r^2$ by differentiating $r$ in proper distance. Inserting $\nabla_X Y=D_X Y+K(X,Y)n$ for spatial fields into the commutator gives $2G_{nn}={}^{(3)}R+(\operatorname{tr}K)^2-|K|^2$. Thus $(1-A+v^2)/r^2-A'/r+2kv/r=\Pi^2+A(\psi')^2+V$, proving (2).

Fix a scale $0<\ell\le1$, using either $\ell=1$ or $\ell=1/2048$ below. Vary only $B\in[1/5,2/5]$. With $y=r/\ell$, $T_j=1-S_0((y-B-j\delta)/\delta)$, prescribe
\[
 v=-2yT_0,\qquad \Pi=\sqrt{12-3\ell^2}\,T_0/\ell,
 \qquad \psi=\Delta T_1 .
\]
Set $\mu(0)=0$ and use (2). For $y\le B$ this gives $\mu=4r^3/\ell^2$, $A=1$ and $K=-2I/\ell$ smoothly through the center. Write $M(y)=\mu(\ell y)/\ell$. The product $\Pi\psi_y$ vanishes pointwise, and $v=0$ wherever $\psi_y\ne0$. Hence
\[
 M_y+y\psi_y^2 M=y^2\big[(12-3\ell^2)T_0^2+\ell^2V+\psi_y^2\big].
\]
Multiplication by $\exp(\int_0^y s\psi_s^2 ds)$ gives an explicit quadrature with $M\ge0$. Since $|\psi_y|<5/8$, $M_y\le13y^2$. Up to $y=B+2\delta\le9/20$,
\[
 \mu/r\le(13/3)(9/20)^2=351/400<1 .
\]
Beyond, $\mu$ is constant and $v=0$. Thus $A>v^2$ everywhere and the two initial derivatives $v\pm\sqrt A$ have opposite strict signs. These are smooth asymptotically flat data with an exactly time-symmetric Schwarzschild end.

**Matching the reference mass.** For $\ell=1/2048$, the mass coefficient at the end of the collar is $\mu_b\le\ell(13/3)(9/20)^3<2^{-12}$. Make the following part of this version of the family. Add to $\Pi$ on $1<r<2$ the pulse
\[
 p(r-1)\sqrt{\frac{2^{-12}-\mu_b}{\int_1^2 s^2 p(s-1)^2ds}} .
\]
Equation (2) adds precisely $2^{-12}-\mu_b$ to the exterior coefficient, preserving $\mu/r<1$ throughout the shell and beyond. This version has $m=2GM_{\rm ADM}H_f=2^{-12}$ for every $B$. The identification follows directly from the Schwarzschild coefficient $1-m/r$ or the ADM surface integral, since $h_{ij}=\delta_{ij}+f(r)\hat r_i\hat r_j$ has $(\partial_j h_{ij}-\partial_i h_{jj})\hat r_i=2f/r$ with $rf\to m$. Only the exterior mass matches the reference example. There is no thin wall, action or parameter $q$ here. The smaller scale raises initial curvature by order $\ell^{-2}$, so a classical low-curvature interpretation at the start requires $GH_f^2\ll\ell^2$.

## Exact collapse threshold inside the homogeneous domain

On $\chi=r/\ell<B$ use the spatially flat homogeneous solution
\[
 ds^2=-d\tau^2+\ell^2a^2(d\chi^2+\chi^2\gamma),\quad
 a(0)=1,\quad \dot\psi=\frac{\sqrt{12-3\ell^2}}{\ell a^3},\qquad
 \dot a=-\frac{D(a)}{\ell a^2},\quad D(a)=\sqrt{4-\ell^2+\ell^2a^6}.
\]
In Cartesian space the extra coefficients $\Gamma^0_{ij}=(\dot a/a)g_{ij}$ and $\Gamma^i_{0j}=(\dot a/a)\delta^i_j$ give $\operatorname{Ric}_{00}=-3\ddot a/a$ and $\operatorname{Ric}_{ij}=(\ddot a/a+2\dot a^2/a^2)g_{ij}$. Substitution and $(a^3\dot\psi)'=0$ verify all equations. The field only increases on the plateau. The integral of $\ell a^2/D(a)$ from zero to one gives the remaining proper time
\[
 \tau_* =\tfrac13\operatorname{arsinh}\big(\ell/\sqrt{4-\ell^2}\big).
\]
For $\ell=1$ this is $\log(3)/6$. The center is a timelike geodesic, and the curvature scalar $12-2\dot\psi^2$ diverges as $a\downarrow0$.

Let
\[
 I(a)=\int_a^1\frac{s}{D(s)}ds,\quad J_\ell=I(0),\quad
 h(a)=\frac{a^2}{D(a)},\qquad L(a)=I(a)+h(a).
\]
In conformal coordinates $x=\ell\chi$, $t=\ell I(a)$ the guaranteed open homogeneous region is $0\le\chi<B-I(a)$, by the domain proof below. At $R=\ell a\chi$ the two null derivatives in the comoving frame are $-\chi/h(a)\pm1$. A trapped point in this region at scale $a$ exists exactly when $B>L(a)$. Direct differentiation gives
\[
 L'(a)=\frac{a(4-\ell^2-2\ell^2a^6)}{D(a)^3}>0\quad(0<a\le1),
 \qquad L(0)=J_\ell,\quad L(1)=1/2 .
\]
Thus the following cases exhaust this pre-influence test.

* **$B>J_\ell$.** There is a unique $a_c\in(0,1)$ with $L(a_c)=B$. For every $0<a<a_c$ the shell $h(a)<\chi<B-I(a)$ is trapped. The central geodesic hits the curvature singularity in finite proper time. No later exterior behavior can remove these events.
* **$B=J_\ell$.** There are no trapped spheres in the open protected region. Every regular point of the central geodesic before $\tau_*$ remains protected, so its curvature still diverges. No regular point at $a=0$ was used to infer a strict sign.
* **$B<J_\ell$.** The predicted first contact of the inward edge with the center is at the positive limiting scale determined by $I(a)=B$. The open protected region contains no trapped sphere and curvature remains bounded as its edge is approached. Determining the subsequent fate requires control of the incoming layer. This calculation gives no global dispersion criterion.

At $\ell=1$, $J_1\simeq0.2780915981271178$. At the matched mass scale $J_{1/2048}\simeq0.2500000055879357$. For $B=2/5$, $a=1/3$, $\chi=1/8$ the point is trapped and protected at either scale, already by $I(a)\le(1-a^2)/(2\sqrt3)$ and $h(a)\le a^2/\sqrt3$. The criterion concerns the initially exact homogeneous domain. Increasing $B$ has no proved ordering property for the subsequent nonlinear exterior.

For arithmetic, expand $(1+z)^{-1/2}$ at $z=\ell^2s^6/(4-\ell^2)\le1/3$. Solving $2(1+z)f'=-f$ recursively gives coefficients $(-1)^n\binom{2n}n/4^n$. Uniform geometric domination justifies integration, with error bounded by the first omitted term of the alternating sum
\[
 J_\ell=\frac1{\sqrt{4-\ell^2}}\sum_{n\ge0}
 \binom{2n}n\frac{[-\ell^2/(4(4-\ell^2))]^n}{6n+2}.
\]
[center_check.py](center_check.py) independently uses a positive expansion about $D^2=4$ and exact rationals. For $b_n=\int_0^1 s(1-s^6)^n ds$, integrating the derivative of $s^2(1-s^6)^{n+1}$ gives $b_{n+1}/b_n=3(n+1)/(3n+4)$. Successive integrated terms have ratio at most $\ell^2/4$, which bounds the entire residual tail.

## Trapping outside an expanding center

Here is a separate countertest to identifying positive central expansion with successful entry into the protected inflating band. Use either scale, including the fixed exterior mass version. Fix $B=2/5$, $\chi_0=1/100$, $\chi_1=1/50$, $r_j=\ell\chi_j$, keep $\psi=\Delta$ in the core and put $T=S_0((r-r_0)/(r_1-r_0))$. Replace only the inner data $0\le r\le r_1$ by
\[
 v=r(1-T-2T/\ell),\qquad \Pi=\frac{\sqrt{12-3\ell^2}}{\ell}\big[T+cT(1-T)\big].
\]
Choose the unique positive quadratic root $c$ of $\int_0^{r_1}s^2\Pi^2ds=(4/\ell^2-1)r_1^3$. The integral is strictly smaller at $c=0$, increases strictly with $c\ge0$ and has positive leading coefficient. Equation (2) gives $\mu(r_1)=4r_1^3/\ell^2$ and hence smooth agreement throughout the original annulus and exterior. Initially $\mu/r=r^2$ up to $r_0$, and $\mu/r\le4\chi_1^3/\chi_0<1$ through the transition.

Inside $r_0$ the protected development is $a=e^\tau$ with $\Pi=0$, a flat slicing of de Sitter by the same curvature calculation. All three expansion rates there equal $+1$. The surrounding homogeneous contracting annulus remains exact wherever $\chi_1+I(a)<\chi<B-I(a)$. At $a=3/5$, $\chi=21/100$ the inequalities
\[
 \chi-\frac{1-a^2}{2\sqrt3}>\chi_1,\qquad
 \chi+\frac{1-a^2}{2\sqrt3}<B,\qquad
 \chi>\frac{a^2}{\sqrt3}
\]
put a strictly trapped sphere in that annulus. Both regions can occur on one spacelike cut. In the annulus $x=\ell\chi+d$ with $d=\int_0^{r_1}A^{-1/2}dr-r_1$ because proper distance changes through the inner transition. The time label is $t=\ell I(a)$ there. Put a tent of height $\ell I(3/5)$ at $x=21\ell/100+d$ supported strictly inside $(r_1+d,\ell B+d)$. At the center the labels are $x=r$ initially and $t=1-e^{-\tau}$ in the de Sitter domain. Put a smaller even trapezoid of height $r_0/8$ with flat top on $|x|<r_0/4$ and base $|x|<r_0/2$. Take the tent half-width strictly larger than its height and smaller than its distances to the edges. Then $|dt/dx|<1$ on the linear pieces, and $t$ lies strictly below the respective incoming edges. Smooth by convolution with a narrow nonnegative even bump of unit integral. The support and slope margins persist, the cut agrees with a comoving expanding slice near zero, and strict trapping persists by continuity. Outside these supports retain the initial slice.

The expanding central event is itself in the black-hole region. On this spacelike cut its outgoing label $x-t$ is smaller than the label at the trapped sphere $S$. For any causal successor $p$ of the event, $x_p-t_p<x_S-t_S$. If $x_p+t_p\ge x_S+t_S$, the intersection proof in the escape test bounds $R(p)$ by $R(S)$. Otherwise the inward sign bounds $R(p)$ by the maximum initial radius on the compact interval $0\le x\le x_S+t_S$. Thus **actual exterior trapping coexists with positive interior expansion**, while the inward sign prohibits a protected anti-trapped band everywhere. The construction gives no claim of eternal expansion of this center.

## Why these are solutions of the Cauchy problem on the claimed domains

We give details because a neighborhood theorem away from $R=0$ alone would leave a gap in the central collapse argument. In the above null labels write $u=t-x$, $v_+=t+x$ (in this section use $z=v_+$), $b=-E\,du\,dz$, $E=e^{2w}$. Use signed odd $R$ across the center and even $w,\psi$. At $t=0$, choose $x$ as signed proper distance. On the positive half the data are
\[
 w=0,\quad w_t=k,\quad R=r,\quad R_x=\sqrt A,\quad R_t=v,\quad \psi_t=\Pi .
\]
The base connection has only $\Gamma^u_{uu}=2w_u$, $\Gamma^z_{zz}=2w_z$, with base Ricci component $-2w_{uz}$. Substituting these into the Ricci formulas above and expanding $(ER^2)^{-1}\partial_a(ER^2 b^{ab}\partial_b\psi)$ gives
\[
 \begin{aligned}
 R_{uz}&=\frac{E(VR^2-1)}{4R}-\frac{R_uR_z}{R},\\
 w_{uz}&=\frac{E+4R_uR_z}{4R^2}-\psi_u\psi_z,\\
 \psi_{uz}&=-\frac{R_u\psi_z+R_z\psi_u}{R}-\frac{E V'}8,\\
 C_i&=R_{ii}-2w_iR_i+R\psi_i^2=0\quad (i=u,z).
 \end{aligned} \tag{3}
\]
The mixed equations determine all second time derivatives. At the initial line $C_z-C_u=\sqrt A(v'-k+r\Pi\psi')$ and
\[
 2(C_z+C_u)=A'+Vr-(1+v^2-A)/r-2kv+r(\Pi^2+A\psi'^2).
\]
Both vanish by (2). Differentiating $C_u$ in $z$ and inserting the first three equations cancels the $V'$ terms and gives $\partial_z C_u=-R_z C_u/R$, with the exchanged equation for $C_z$. Thus the constraints propagate away from the axis.

**Off-axis existence and finite speed.** On a compact initial subinterval with $R>0$ the mixed equations have form $Y_{tt}-Y_{xx}=F(Y,Y_t,Y_x)$ with $Y=(R,w,\psi)$ and smooth $F$. For zero initial data the inhomogeneous solution is
\[
 (\mathcal K F)(t,x)=\tfrac12\int_0^t\int_{x-t+s}^{x+t-s} F(s,y)\,dy\,ds.
\]
Differentiate the endpoints to check the equation and data. For nonzero data add the average of the two initial endpoint values plus half the initial velocity integral between them. On the shrinking triangle of height $d\le1$, function and first derivative norms of $\mathcal K F$ are bounded separately by $d\sup|F|$. In a fixed closed $C^1$ ball around the initial free solution keeping $R$ separated from zero, the map adding $\mathcal K F$ therefore preserves the ball and shrinks differences by at least a factor two for small enough $d$. Iterates converge by the geometric series, and integration identifies the limit derivatives. Spatial differentiation $j\ge1$ times gives a uniform bound for the $C^1$ norms of the $j$th spatial derivatives of the iterates on the same interval. Indeed the leading terms are first derivatives of $F$ in its arguments multiplying these norms under a time integral, all remaining terms bounded by induction. The maximum over any finite set of consecutive iterates starting at the free solution obeys $M(t)\le C_j+C_j\int_0^t M(s)ds$, hence $M(t)\le C_je^{C_jt}$ by multiplying the integrated bound by the negative exponential. One more spatial derivative and the equations bound both directional derivatives of the preceding quantities. On a compact triangle take a convergent subsequence on a countable dense grid and use equicontinuity to get uniform convergence. Integrating identifies each derivative, and repeated use of the equations recovers all time derivatives. This proves smooth local existence. The same difference estimate on successive short triangles proves uniqueness wherever the backward cones stay away from the axis.

**The axis and uniqueness.** For existence at the axis the solutions here are explicit. For uniqueness, work on a compact triangle reaching the regular axis, with reflection so each nonempty spatial section through the axis is symmetric. Define
\[
 m_R=R(1+E^{-1}(R_t^2-R_x^2)),\quad P=m_R/R^3,\quad Z=R\psi,\quad \mathcal D=\partial_t^2-\partial_x^2 .
\]
Regularity gives $R_x(t,0)=e^{w(t,0)}$, by equality of the limiting circumference and $2\pi$ times proper radius, and $R(t,0)=0$. Thus $R/x$ is bounded above and separated from zero on such a triangle. Direct differentiation of $m_R$ using (3) gives
\[
 (m_R)_x=R^2\left[V R_x+E^{-1}\big((\psi_t^2+\psi_x^2)R_x-2R_t\psi_t\psi_x\big)\right]. \tag{4}
\]
This identity uses no division by $R_x$. Integration from zero bounds $P$. The equations also give
\[
 \mathcal D R=ER(V-P),\qquad
 \mathcal D Z=ER[(V-P)\psi-V'/2],\qquad
 \mathcal D w=EP-\psi_t^2+\psi_x^2. \tag{5}
\]
Compare two smooth solutions with the same initial data, using $M(t)$ for the spatial supremum of absolute differences of $w,R,Z$ and the first derivatives of $R,Z$. Constants below may depend on the triangle and the two smooth solutions. For $x>0$, oddness and integration imply $|\delta R|+|\delta Z|\le 2x M(t)$. From $Z=R\psi$ and its first derivatives,
\[
 |\delta\psi|\le C M(t),\qquad
 |\delta\psi_t|+|\delta\psi_x|\le C\min(1,M(t)/x).
\]
The bound by a constant uses smoothness of both solutions. In (4) the difference of the integrands is bounded by $C x^2\min(1,M(t)/x)$ on the bounded interval after increasing $C$. Integrate it and include the change of denominator to obtain $|\delta P|\le C\min(1,M(t)/x)$. Hence the first two source differences in (5) are bounded by $CM(t)$ and the third by $C\min(1,M(t)/|x|)$. For the first two take one derivative of $\mathcal K$ as needed. For the third take only values, so the singular factor is integrated in space. On an interval of bounded length the integral is at most $C M(1+|\log M|)$ for $0<M<1/2$. Consequently for a short interval from equal data,
\[
 M(t)\le C\int_0^t M(s)(1-\log M(s))ds,
\]
where the integrand at zero is zero. Add $\epsilon>0$ to the right, calling the result $Y(t)$, keeping $Y<1$ by shortening the interval. Then $Y'\le CY(1-\log Y)$ by monotonicity, so $1-\log Y(t)\ge (1-\log\epsilon)e^{-Ct}$. Sending $\epsilon$ to zero proves equality of the solutions. The argument repeats throughout the compact triangle. For a backward cone crossing the axis one may take its union with its reflection. On sections touching the axis this is a symmetric interval. On any sections split into two intervals, use the result up to the split and ordinary off-axis uniqueness on compact subtriangles with feet strictly off the axis, then continuity at their boundary. In particular every compact subtriangle of the centered homogeneous domain has unique evolution.

**Gluing and the end.** On the exact exterior beyond $r_b$ after all matter, put $f=1-\mu_\infty/R$ and use $b=-f\,dT^2+f^{-1}dR^2$. The connection entries $\Gamma^T_{TR}=f'/(2f)$, $\Gamma^R_{TT}=ff'/2$, $\Gamma^R_{RR}=-f'/(2f)$ give $\operatorname{Ric}^b=-f''b/2$ and $\nabla^2 R=f'b/2$. Both Ricci formulas vanish since $Rf'=1-f$ and $Rf''=-2f'$. The $T=0$ data agree. In $Y=\int_{r_b}^R dR/f$ the domain $Y>|T|$ lies over the vacuum exterior and contains future outgoing rays $Y-T=\mathrm{const}>0$ reaching arbitrarily large $R$. They are complete since $d^2R/ds^2=0$ there. Relabel their null coordinates by initial proper distance to use the same gauge.

Take the union of the exact centered triangle, any exact annular diamond used above, the exterior domain and short triangles covering the remaining initial intervals. Each point comes with its full backward cone to the data. On overlaps the previous uniqueness proofs apply to these cones, so the fields glue smoothly. One can add a short past neighborhood by the same construction run backward. The initial data are Cauchy in this union, since past-directed curves from the future stay in a compact cone down to the initial line and cannot end earlier. In the quotient their speeds are bounded by one, and angular speeds are bounded on compact subsets with $R>0$. At an axis limit the angles collapse to the same point. A limit before the initial line would allow a timelike continuation. The past side works in reverse. Equivalently one can take the union of all smooth solutions with this triangle property in the fixed gauge, since uniqueness on overlaps gives a single smooth metric. These arguments require no global regularity theorem for the incoming transition layer.

The missing global question for subthreshold radii is whether there is subsequent trapping or dispersion after the layer arrives, with a threshold and boundary orbit if they exist. Neither outcome could produce the specified expanding areal band under (1). Semiclassical negative null convergence can invalidate (1), so a semiclassical centered threshold would require an independent evolution theorem for that theory.
