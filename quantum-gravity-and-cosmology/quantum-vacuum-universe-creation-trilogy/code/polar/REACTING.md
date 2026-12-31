# An axial Kerr matching with a reaction driven by squeezed fields

## What the counterexample tests

There is a local obstruction to deducing either early bound from regularity, the Hadamard condition, the mean semiclassical Einstein equation, classical null energy and a component cutoff. Here is an explicit construction with all five properties. The **past geometry in the tube is exactly Kerr** up to a spacelike matching surface, to all orders. We choose the quantum state and design a classical matter model. This freedom matters.

Take $M=10^{38}$, spin $.90$, $h=.001$, $L=2(1-\sqrt{.19})M/999$, $t=\lambda/L$, $-U\cdot\ell=1$, $N=10^{36}$ and $\epsilon=10^{-36}$. The solution is smooth on an open neighborhood of one axial null segment $0\le t\le .3$. It has $N$ independent copies of a minimally coupled massless real scalar in a positive Gaussian Hadamard state. Gravity is Einstein gravity with zero cosmological constant. The classical source is a wave map with a smooth positive definite target metric. It has positive kinetic energy. We verify its equation as well as every component of Einstein's equation.

* The frame satisfies $N\max|R_{abcd}|<6.5\cdot10^{-37}$. The optical distance starts at 1 with derivative $-h$. It turns in $(.250020,.250031)$ with $D_*>.9998$.
* Already at $t=10^{-5}$ an inverse-square upper bound on the actual source needs **$A\epsilon>200000$**. Both the early signed error budget and the original signed comparison fail at $.25$. Only $0<\beta<1.96\cdot10^{-80}$ is used from the stationary calibration.
* The channel is a **decrease of the smooth derivative covariance along an entire null segment** by a family of highly boosted squeezed packets. Their conjugate fluctuations can reside away from the segment. Negative pressure alone would be insufficient to demonstrate a solution. The construction below includes the compensating positive classical stress, which cancels the quantum stress exactly in the local Kerr past and only partly in the subsequent null projection.

This is a local spacelike matching. The patch of the matching surface need not determine the entire later segment. Additional data can enter from outside the patch. It provides no extension through a collapsing rotating body to an asymptotically flat past, no incoming vacuum prescription there and no preparation with specified collapsing matter. In particular the wave map is designed *after* choosing the state and geometry. No conclusion follows about that more restricted global initial value problem, an astrophysical state, stability, stress fluctuations, a closed anti-trapped surface or a daughter universe. The reference state used to construct the packets has an auxiliary past. Einstein's equation is imposed on the final physical neighborhood only.

## 1. The metric, clock and sharp optical test

Use $s$ for the **old** Kerr affine parameter on the axis. In outgoing Kerr coordinates the axial metric is
$-(1-2Mr/(r^2+a^2))du^2-2du\,dr$. The axis is totally geodesic since geodesics with invariant initial vectors are fixed by rotations. On it $\Gamma^a_{rr}=0$, so $\ell_0=-\partial_r$ is affine. Choose the interior orientation with decreasing $r$ future, $u$ constant, $r(0)=(1-\sqrt{.19})M+L$. The other null vector $m$ in the axial plane is fixed by $m\cdot\ell_0=-1$. It is parallel since both its inner products are constant. Let $U_0=m+\ell_0/2$ and use a parallel screen. The frame facts about Kerr used below are verified in §2.

Extend $s$ to a scalar with $ds=-U_0^\flat$, $\nabla^2s=0$ on this line. In Kerr take the exponential of $u_1m+x^i e_i$ based at affine position $s_0$ with parallel $e_i$ and put $s=s_0+u_1/2$. In these coordinates all connections vanish on the line. The transverse ones vanish by the exponential geodesics and polarization, the others by parallel transport, torsion freeness and affine parametrization. The chart exists on a thin tube by local invertibility and compactness of the embedded segment. Its rotations act in the screen. The level $s=0$ is spacelike nearby.

Put $k=1/250$, $b=10^{-5}$ and choose
\[
 q(t)=k\frac{p(t)}{p(t)+p(b-t)},\qquad
 p(t)=\begin{cases}\exp(-b/t)&t>0,\\0&t\le0.\end{cases}
\]
Let $c''=qc$, $c(0)=1,c'(0)=0$ and $J(t)=\int_0^t c(v)^{-2}dv$. The positive solution is 1 for $t\le0$, and $1\le c(t)\le\cosh(\sqrt k t)$ for $t\ge0$ by iteration of the Volterra equation. Define the actual metric by
\[
 g=e^{2\psi(s)}g_K,\qquad \psi(LJ(v))=\log c(v).
\]
This is smooth and equal to Kerr throughout $s\le0$. Use an interval containing $-4\le v\le4$ for the auxiliary geometry in §3. Only a narrow neighborhood of the short physical segment will need matter. In the indicated interval $r/M\in(.55,.58)$ on the axis.

The connection change under this rescaling is
$\delta^a_b\psi_c+\delta^a_c\psi_b-g_{K,bc}\psi^a$ by metric compatibility. Thus $\ell=c^{-2}\ell_0$ is affine, $d\lambda/ds=c^2$ and **$s=LJ(t)$**, with $t$ the new affine time. The other parallel directions are $m$ and $c^{-1}e_i$. For $m$ the two terms in the axial plane cancel because $d\psi$ has no screen part. Take $U=m+\ell/2$. Differentiating the connection change gives
\[
 R^g_{abcd}=e^{2\psi}(R^K_{abcd}
 +g^K_{ac}B_{bd}-g^K_{ad}B_{bc}-g^K_{bc}B_{ad}+g^K_{bd}B_{ac}),
\quad B=-\nabla_K^2\psi+d\psi^2-\tfrac12|d\psi|_K^2g_K .
\]
Here squares of covectors without a norm denote tensor products. Since $\psi_s=cc'/L$, on this line
\[
 B=-\frac{c^4 q}{L^2}ds^2+\frac{(cc')^2}{2L^2}g_K,
 \qquad R^g_{\ell\ell}=-2q/L^2 .
\]
An invariant twist-free sheet with the specified initial derivative exists locally. In a freely falling frame through the starting point take a rotation-invariant spacelike disk in the initial time plane with longitudinal height $C(x^2+y^2)/2$. The null normal $U+e_\parallel$ with $e_\parallel=\ell/2-m$ at the center has screen derivative $-C I$ there by differentiating orthogonality. Choose $C=h/L$ and propagate normally. On the axis the symmetric optical matrix stays scalar by rotation symmetry. Its Jacobi matrix solves $D''=qD$ by tracing the screen curvature, hence
\[
 D(t)=c(t)(1-hJ(t)).
\]
Direct differentiation gives the same equation. This is positive through $.3$ and the sheet can be thinned about the embedded central ray to avoid neighboring intersections.

For constant $k$ starting immediately, the positive solution is $\cosh(xt)-(h/x)\sinh(xt)$, $x=\sqrt k$. If the start is delayed to $b$, use $1-ht$ up to $b$ and then $(1-hb)\cosh(x(t-b))-(h/x)\sinh(x(t-b))$. For two positive solutions $Z_1,Z_2$ with ordered sources $q_1\le q_2$, $(Z_1 Z'_2-Z'_1 Z_2)'=(q_2-q_1)Z_1Z_2\ge0$. Common initial data order the logarithmic derivatives and then the distances. Thus the first turn lies between
\[
 x^{-1}\operatorname{atanh}(h/x)\quad\text{and}\quad
 b+x^{-1}\operatorname{atanh}(h/[x(1-hb)]) .
\]
The actual acceleration stays positive for $t>0$. The delayed minimum $\sqrt{(1-hb)^2-h^2/k}$ is a lower bound. The numerical interval above follows by integrating the geometric series, retaining $1+y^2/3$ in $\operatorname{atanh}(y)/y$ and bounding the upper sum by $1+y^2/[3(1-y^2)]$.

The optical source is $f=q$. At $b$ the required product is at least $k(1-b)^2\epsilon/(N\beta)$. The cap $4\epsilon L^2/N$ exceeds $k$, and even at $.3$ the template with product $250.98407$ is below $k$. Thus these are early times for both proposed comparisons. At $.25$ the signed excess over a comparator bounded by $B/(1-t)^2$ is at least $k(1/4-b)-B/3$. Taking $B=N\beta$ and $100\beta$ respectively proves both failures. 

Could tightening the curvature fraction after the fact rescue the product test? At $b$ the null Ricci magnitude is $2k/L^2$. Expanding both screen contractions with $\ell=U+e_\parallel$ bounds the magnitude by eight times the largest frame component. Any admissible $\epsilon'$ must therefore satisfy $\epsilon'\ge Nk/(4L^2)$. Even its smallest possible product obeys
\[
 A\epsilon'\ge k^2(1-b)^2/(4L^2\beta)>15000.
\]
The comparison still needs the early law at $b$ if the product is at most $250.98407$. In fact the cap there is at least $k$ and such a product would put the template below $k$.

## 2. Component control and the Kerr identities

[reacting.py](reacting.py) verifies the following algebra over integer polynomials and the threshold arithmetic over rationals. It can be replayed with `python3 -B reacting.py`. The output is [recorded](evidence/reacting.log). It does not numerically construct the quantum state.

In units $M/10$, write $m_0=10$, $a=9$, $z=\cos\theta$, $S=1-z^2$, $A=r^2+a^2$, $H=r^2+a^2z^2$ and $w=2m_0r$. The outgoing metric is
\[
 -du^2-2du\,dr+2aS\,dr\,d\phi+
 H\,dz^2/S+AS\,d\phi^2+(w/H)(du-aS\,d\phi)^2 .
\]
The polar singularity is removable. With $X,Y=\sqrt S(\cos\phi,\sin\phi)$, $S\,d\phi=X\,dY-Y\,dX$ and the two angular terms preceding the last square become $A(dX^2+dY^2)+r^2(XdX+YdY)^2/(1-S)$. The check multiplies the metric and its inverse, forms the connection and contracts the curvature for every Ricci entry. For the common denominator $d=HS$ the derivative numerator of $p/d^j$ with denominator $d^{j+1}$ is $d\partial p-jp\partial d$. The all-lowered curvature has denominator $4d^7$. Taking seven derivatives at $z=1$ after verifying all lower zeros gives
\[
 |R_{urur}|=2m_0|r(r^2-3a^2)|/A^3,\qquad
 |R_{urz\phi}|/A=2m_0|a(3r^2-a^2)|/A^3 .
\]
These are the magnitudes of the axial-plane sectional component and the mixed component with the oriented screen, since the limiting screen bivector is $-\partial_z\wedge\partial_\phi/A$. Both magnitudes in physical units are below $4/M^2$.

For completeness these two entries bound all the others in **any** orthonormal axial frame. Rotations kill entries with an odd number of screen indices. Write $R_{AiBj}=P_{AB}\delta_{ij}+Q_{AB}\varepsilon_{ij}$ for axial indices $A,B$ and screen indices $i,j$. Pair symmetry makes $P$ symmetric and $Q$ antisymmetric. Contraction of the Ricci entries in the axial plane fixes $2P$ from the axial sectional entry, and the screen trace fixes the screen sectional entry of equal absolute size. The cyclic identity gives $2Q_{AB}=R_{AB23}$ with $\varepsilon_{23}=1$. Boosting within the axial plane or rotating the screen preserves the bounds.

For an actual parallel orthonormal frame $E_a$ as in §1, the $c E_a$ form such a Kerr frame and $|ds(cE_a)|\le c$. On $[0,.3]$ put $z_*=k(.3)^2$. The Volterra bounds give $c\le(1-z_*)^{-1}$ and $c'\le .3k/(1-z_*)$. Thus $|B(cE_a,cE_b)|<1.01 k/L^2$. There are at most two nonzero metric factors in the four-term curvature correction for each independent component. The remaining overall $c^{-2}$ can be discarded in an upper bound. This gives
\[
 N\max |R_{abcd}|\le N(4/M^2+2.02 k/L^2)<6.5\cdot10^{-37}.
\]
This is a bound on the *total* curvature. Individual stresses in the cancellation below are not subject to this small bound.

## 3. A narrow tube and a reference state on the actual metric

We give details of the short-distance estimates because a pointwise Hadamard expansion with no control along the segment would be inadequate.

### Geometry of the rescaling

Repeat the exponential construction of §1 using the actual metric and its parallel null frame. Let $\Phi_\delta(V,U,X)$ denote the point with affine base parameter $LV$ and exponential vector $L(\delta^2 U m+\delta X^i E_i)$. Here the coordinate $U$ replaces the observer notation of §1. On compact sets in these variables
\[
 G_\delta=(L\delta)^{-2}\Phi_\delta^*g
 \longrightarrow G_0=-2dU\,dV+dX^2+q(V)|X|^2dV^2
 \quad\text{in every fixed }C^j\text{ norm}. \tag{1}
\]
Indeed all first metric derivatives vanish on the line. In unscaled coordinates $R_{ViVj}=-\partial_i\partial_j g_{VV}/2$ there because first derivatives vanish identically along it. The screen curvature from §1 is $-q\delta_{ij}$ in the dimensionless metric. Taylor's integral remainder now gives (1), including derivatives. The difference is $O(\delta)(|U|^2+|X|^2)$ in components on fixed compact sets.

For $G_0$, use $Y=X/c(V)$, $u=U-(c'/2c)|X|^2$, $v=J(V)$. Direct substitution gives
\[
 G_0=c(V)^2(-2du\,dv+dY^2).
\]
The scalar curvature vanishes since $c$ depends on one null coordinate, and direct differentiation gives $\Box_{G_0}(c^{-1}w)=c^{-3}\Box_{\rm flat}w$. Denote half the signed squared geodesic distance by $\sigma$ and the square root of the inverse volume distortion in exponential coordinates by $P$ (the square root of the van Vleck determinant). Put $d=V-V'$ and $j=J(V)-J(V')$. For $G_0$,
\[
 2\sigma_0=\frac d j(-2\Delta u\,j+|\Delta Y|^2),\qquad
 P_0=\frac{d}{c(V)c(V')j}. \tag{2}
\]
The quotients use their smooth values at $d=0$. To verify the first identity, parametrize the geodesic by $s\in[0,1]$. Then $\dot V=d$, $\ddot X=d^2 q X$ and $Y$ interpolates linearly in $J$. Integrating the metric speed square gives (2). The map from initial velocity to endpoint is triangular in the order $V,X,U$. Its two identical transverse diagonal entries are $c(V)c(V')j/d$, by solving the same scalar equation with initial value zero and derivative one. The two other diagonal entries are one. This proves the volume claim and global nondegeneracy of this branch.

### Constructing initial data and propagating them

Use $T=(V+U)/\sqrt2$, $Z=(V-U)/\sqrt2$. On a fixed compact cylinder take a sufficiently small **fixed** $\rho>0$ and use a smooth metric equal to $G_0$ for $T\le-1/2$ and $G_\rho$ for $T\ge-1/4$, interpolated linearly with a smooth cutoff between. Use this on a neighborhood of the backward cones from
\[
 -.05<T<.25,\qquad |(Z,X)|<.3
\]
down to $T=-1$. This smaller region contains the compact central segment. The limiting causal speed in $T$ is at most 1 since $q\ge0$, so speed $1.1$ suffices for small $\rho$. Initial balls of radius 2 suffice. All the geodesics for pairs in $-1\le T\le .25, |(Z,X)|\le2$ and slight enlargements can be kept inside the coordinate domain. Here are details for using one smooth distance branch.

For the limiting geodesics $V$ stays between endpoint values and $|X|\le2$ by convexity of $|X|^2$. If the endpoint screen norms are at most $R$, the transverse action $\int_0^1(|\dot X|^2+d^2q|X|^2)ds$ is minimal by its equation and positivity of the quadratic variation. Its excess over $|\Delta X|^2$ is at most $d^2 kR^2$ by the linear trial path. The path differs from linear interpolation in norm by at most $d^2 kR/8$ by integrating $\ddot X$ with zero endpoint errors. Constancy of the metric speed square gives
\[
 |U-U_{\rm lin}|\le \tfrac34 |d| k R^2.
\]
Indeed integrate $2d\dot U=|\dot X|^2+d^2q|X|^2-2\sigma_0$ up to an intermediate point and subtract the corresponding fraction of the full integral. The cross term with the linear transverse velocity costs at most $d^2 kR^2/2$ and the remaining nonnegative excess at most $d^2 kR^2$. These bounds cover $d=0$ by continuity. In particular geodesics between points of the initial ball stay below $T=-1/2$. Invertibility of the endpoint map in (2), smooth dependence of ordinary differential equations and compactness give a single smooth nearby branch for the interpolation at small $\rho$. The same argument applies to its subsegments, since those of the limiting geodesics also have invertible endpoint maps. We use only this branch and small enlargements of it. One can smoothly continue the interpolated metric away from the cylinder to a bounded perturbation of a flat metric with spacelike slices, using a spatial cutoff on the nonnegative $dV^2$ term and on the uniformly small corrections.

On the initial ball take the value, normal derivative and mixed normal derivative data of the bisolution
\[
 W_0(x,y)=\frac{1}{c(V)c(V')}W_{\rm flat}((u,v,Y),(u',v',Y'))
          =\frac{P_0}{8\pi^2\sigma_{0,+}} .
\]
Here $\sigma_+$ uses the future positive-frequency prescription, i.e. time difference $\Delta T-i0$ in an oriented inertial frame. The flat kernel is
\[
 \int_{\mathbb R^3}\frac{e^{-i|p|(t-t'-i0)+ip\cdot(x-y)}}{2|p|(2\pi)^3}\,d^3p
 =\frac1{4\pi^2(|x-y|^2-(t-t'-i0)^2)}
\]
by radial integration. Thus the data are positive. Restriction and normal differentiation on a spacelike slice are legitimate on smooth tests. In spacelike graph coordinates the phase gradient with respect to the graph coordinates has norm bounded below by a positive constant times $|p|$, so repeated integrations by parts absorb any fixed powers of momentum. This also applies patchwise after the conformal coordinate change. The antisymmetric part gives the canonical commutator. On a flat time plane this follows immediately by differentiating the Fourier integral. For an arbitrary local spacelike graph, the antisymmetric kernel has support on the light cone by the displayed boundary value. Green's identity between the graph and a plane gives the same solution formula from the two data, since the current $f\nabla g-g\nabla f$ of two waves is divergence-free. This checks the delta normalization and zero equal-slice field commutator locally by shrinking the graph patch. Distinct initial points are spacelike by (2) and the speed bound. Conformal rescaling preserves that current integral since the normal, volume and two fields give factors $c^{-1},c^3,c^{-2}$ and derivatives of $c$ cancel.

Evolve these data with the interpolated massless wave equation in each argument. Positivity persists by pulling tests back with the real Cauchy solution operator, and the same Green identity propagates the commutator. For clarity, the local evolution estimates used here follow by multiplying the wave equation by the normal derivative, integrating by parts, and including the squared field in the energy. On compact spacelike slices the energy is equivalent to the integral of $|\partial_T w|^2+|\nabla_x w|^2+|w|^2$. Derivatives falling on smooth metric coefficients cost a bounded multiple of the energy. Through shrinking balls moving faster than the light cones the boundary flux is nonpositive by $2|ab|\le a^2+b^2$ in an orthonormal frame. Commuting spatial derivatives to order $j$ and eliminating second time derivatives by the equation gives
\[
 E_j'\le C_j E_j+C_j\|\Box w\|_{H^j}^2,\qquad
 E_j\asymp\|w\|_{H^{j+1}}^2+\|\partial_T w\|_{H^j}^2 .
\]
One construction of the smooth evolution is to use the first order system for the field, its normal derivative and spatial derivatives. Its principal part is common shift transport plus lapse times the spatial divergence and gradient acting on the last two components. Weighting by the spatial inverse metric makes these matrices symmetric. After the smooth square root change to Euclidean energy, project on finitely many Fourier modes on a larger periodic box. The differentiated estimates hold uniformly since the projections commute with spatial derivatives and are orthogonal. Bounds at two higher orders make the omitted Fourier remainders tend to zero in the lower energy estimate, hence give the smooth solution for smooth data. The gradient constraint propagates by differentiating the field equation for the first order system. Duality using Green's identity gives distributional data evolution. Finite propagation localizes all results to the stated balls.

### Why these data are Hadamard over the whole required set of pairs

We give the local subtraction and the propagation argument explicitly. In the following formulas use the interpolated metric on its regular distance branch. Write $D=\nabla\sigma\cdot\nabla$ in the first variable, $B=(\Box\sigma-4)/2$. The transport equations
\[
 h_0=P,\qquad (D+B)P=0,\qquad
 (D+B+j)h_j=\Box h_{j-1}\quad(j\ge1)
\]
follow for $P$ by differentiating the exponential volume density along radii and define the other smooth functions uniquely. Along a radial parameter $r$ the operator $D$ is $r\partial_r$, so divide by $P$, multiply by $r^j$ and integrate from zero.

Here is a derivation of the endpoint symmetry needed for using these transports in both arguments. It uses only finite Taylor coefficients of a formal Gaussian integral. Form
\[
 K_t(z,x)=C t^{-2} e^{i\sigma(z,x)/(2t)}
 \sum_{j\ge0}(it)^j h_j(z,x)
\]
with $C$ normalizing the flat Fresnel Gaussian to unit mass. Substitution using $|d\sigma|^2=2\sigma$ gives $(\partial_t-i\Box_z)K_t=0$ as a formal series. Expand
$\int K_{(1-a)t}(z,x)K_{at}(z,y)\,d\mathrm{vol}(z)$
only at the critical point between the endpoints, $0<a<1$. The phase there is $\sigma(x,y)/(2t)$. The Hessian is nonsingular since a kernel vector would vary the joining point with matched velocities, giving a zero-endpoint Jacobi field. In the limiting plane wave, and hence on the nearby branch, such a field is zero by invertibility above. After taking out the factor $1/[a(1-a)]$ the Hessian is smooth and nonsingular even at the endpoints. This follows directly by taking $a\to0,1$ in the weighted sum of the two squared distances.

For the formal expansion subtract the critical value and write the remaining weighted phase as a quadratic form in the displacement with smooth matrix by Taylor's integral remainder. A smooth local congruence to the constant diagonal signature matrix exists by orthogonalization at the center followed by elimination with nonzero pivots nearby. The resulting variables are coordinates by invertibility at the center. For the quadratic phase $i\sum s_j w_j^2/(4t a(1-a))$, $s_j=\pm1$, use the flat mass and the moment rule
$\langle w_j p\rangle=2it a(1-a)s_j\langle\partial_jp\rangle$.
This rule follows by one integration by parts with vanishing Gaussian damping taken as a limit. It annihilates total derivatives of the phased integrand to every order, so changes of variables and parameter differentiation, which contribute such divergences from moving coordinates, obey ordinary integral calculus coefficient by coefficient. Each coefficient uses finitely many Taylor terms. Differentiating with respect to $a$ now gives zero by the formal wave-in-$t$ equation above and integration by parts in $z$ between the two factors. At $a\downarrow0$ all positive Gaussian moment orders have a factor $a(1-a)$ and the zeroth order has the unit local mass of the shrinking kernel because $P(y,y)=1$. This leaves $K_t(y,x)$. At $a\uparrow1$ it leaves $K_t(x,y)$. Comparing powers gives $h_j(x,y)=h_j(y,x)$ without a convergence assumption on the formal series.

For a fixed arbitrarily large integer $m$ put
\[
 H_m=\frac1{8\pi^2}\left(\frac{P}{\sigma_+}
    +\sum_{j=0}^m v_j\sigma^j\log\sigma_+\right),\qquad
 v_j=\frac{(-1)^{j+1}}{2^{j+1}j!}h_{j+1}.
\]
The log scale is fixed once in physical units. Direct differentiation gives $\Box_xH_m$ smooth plus $(8\pi^2)^{-1}\sigma^m\log\sigma_+\Box v_m$, and likewise in $y$ by symmetry and conjugation. Indeed the pole cancels by $2(D+B+1)v_0=-\Box P$, the log coefficients by $2j(D+B+j+1)v_j=-\Box v_{j-1}$. These identities hold distributionally. Away from the diagonal on a null cone this follows by one-dimensional boundary values with $\sigma$ as coordinate. At the diagonal use normal coordinates about the second point. The leading flat pole solves the homogeneous wave equation by the Fourier integral above. The metric corrections to the principal coefficients vanish quadratically and the first order coefficients linearly. All other differentiated terms there have singular scaling strictly less than the fourth inverse power of coordinate distance and cannot leave a distribution supported at a point. Explicitly, rescaling a test by $x\mapsto x/r$ costs at worst $O(r^{4-j}(1+|\log r|))$ for singular order $j<4$, whereas a nonzero delta or derivative has a test with nonvanishing limit or growth.

In the $G_0$ region $P_0$ depends only on the two $V$ coordinates and $\Box_x P_0=0$. Thus $H_m$ gives exactly the initial data of $W_0$ in a neighborhood of the initial pairs, including their first normal derivatives. The difference between the evolved kernel and $H_m$ has arbitrarily many prescribed continuous derivatives for $m$ sufficiently large. To see this, first evolve its data at the initial $y$ slice (value and $y$ normal derivative) as functions of $x$ with zero initial data and sources from $-\Box_x H_m$. Then evolve in $y$ with these data and source $-\Box_y H_m$. The displayed energy estimate, also applied to parameter derivatives, and the Fourier bound $\sum_{n\in\mathbb Z^3}(1+|n|^2)^{-2}<\infty$ to pass from Sobolev norms to continuous derivatives suffice. The remainder sources are at least $C^{m-1}$, so any fixed derivative loss is harmless. No uniformity as $m\to\infty$ is needed.

Finally undo the fixed dilation $\Phi_\rho$ on the smaller region, multiplying the two-point function by $(L\rho)^{-2}$ for the physical metric. The transport equations show directly that a constant scaling multiplies $\sigma$ by the length factor squared and $h_j$ by its inverse $2j$-th power. The log-scale shift is smooth to the required order. Denote the resulting physical reference state by $W$. Its restriction is positive and has the Hadamard estimates above on an open set of pairs containing the entire segment squared. The construction respects axial rotations. This establishes existence and the regularity needed below without assigning a value to the unknown stress of an incoming Kerr vacuum.

## 4. A uniform, tunable negative derivative covariance

### Taking a second, variable dilation

Keep $W$ and $g$ fixed. For $0<\delta\ll\rho$ consider
\[
 W_\delta=(L\delta)^2(\Phi_\delta\times\Phi_\delta)^* W .
\]
On scaled compact sets collapsing onto the segment (or a small extension of it) the distance branch is the one from (1). Indeed geodesics given by the scaled endpoint map near those of $G_0$, when expressed in the fixed $\rho$ chart, approach the central geodesic between the corresponding axial points. Uniqueness of the nearby branch there identifies them. Thus the physical $\sigma$ pulls back to $(L\delta)^2\sigma_{G_\delta}$ and the volume factor to $P_{G_\delta}$. On pairs with $2\sigma_0$ bounded below by a positive constant we have
\[
 W_\delta\longrightarrow K_0=\frac{P_0}{4\pi^2(2\sigma_0)}
 \quad\text{in }C^1. \tag{3}
\]
The finitely many physical log coefficients and the regular remainder from §3 are bounded with their first derivatives before the pullback. Their scaled contributions are $O((L\delta)^2(1+|\log(L\delta)|))$ on these sets. Thus (3) is real in the limit even if there were a smooth imaginary remainder.

On a sufficiently small fixed coordinate ball about a scaled point, the convergence also holds in distributions on the ball squared with the positive-frequency prescription. For each second argument use normal coordinates of $G_\delta$ in the first. The coordinate maps, Jacobians and their derivatives converge smoothly by (1) with uniform invertibility. The pole is then the same flat boundary value used above against a converging family of smooth compact tests. The logarithm is locally integrable there, including its bounded imaginary step, and multiplied by the vanishing factor just estimated. This proves an upper bound independent of $\delta$ for $W_\delta(\chi,\chi)$ for any one smooth real test density $\chi$ in such a ball. No evaluation of a variance at a point or on a null curve is used.

### Choosing packet centers

Let $x=(V,0,0)$ on the scaled segment. For a center $y=(w,u,Y_*)$ in the original $(V,U,X)$ coordinates of (1), the squared distance to $x$ is
\[
 2\sigma_0(x,y)=2(V-w)u+\int_0^1
 (|\dot X|^2+(V-w)^2 q |X|^2)\,ds
 \ge 2(V-w)u+|Y_*|^2 ,
\]
where $X$ is the transverse interpolating geodesic. Fix any base value $v_0\in[0,.3]$. Choose three centers with $w=v_0$, $u=1/10$ and $Y_*$ respectively $(1,0),(-1,0),(0,1)$, and a fourth with $w=v_0+.01$, $u=0$, $Y_*=(1,0)$. Every center is spacelike separated on this branch from **every** point of the segment with a uniform positive margin. At $V=v_0$ the first three gradients of $2\sigma_0$ in $(V,U,X)$ are $(2u,0,-2Y_*)$. The transverse action differs from the straight kinetic action by $O((V-w)^2)$ as in §3, and $P_0=1+O((V-w)^2)$. The corresponding $d_x K_0$ therefore span the three covectors with vanishing $U$ component. The fourth has nonzero $U$ component since $\partial_U(2\sigma_0)=-2(V-w)$ and $P_0$ is independent of $U$.

Replace point centers by smooth nonnegative test densities $\chi_i$ of total mass one supported in sufficiently small balls. The strict spanning condition persists near $v_0$ by continuity. Use a finite cover of the compact segment by these neighborhoods, keeping **all** packets. Every support still has positive distance margin to the whole segment. The limiting real gradients of $K_0(\cdot,\chi_i)$ have sum of squares bounded below by a positive multiple of the Euclidean coordinate norm squared, by compactness of the product with the unit tangent sphere.

Set $n_i^2=W_\delta(\chi_i,\chi_i)$. These quantities are bounded above as just shown, and bounded away from zero. Indeed choose a smooth nonnegative probe of integral one near a point of the line, with bounded scaled variance by the same normal coordinate argument. Its cross covariance with each packet converges to a strictly positive real number by (3). Positivity and the two-by-two determinant bound give the required lower bound.

### Exact positive covariance replacement

Use physical test densities $f_i=(\Phi_\delta)_*\chi_i$. Write
\[
 z_i=\frac{W(\cdot,f_i)}{\sqrt{W(f_i,f_i)}}=A_i+iB_i .
\]
These are smooth solutions. For smoothness, the regular parts in §3 can be taken to any prescribed differentiability. For the singular terms integrate in normal coordinates centered at the unsmeared variable near coincidence. Elsewhere along the distance cone, $d_y\sigma\ne0$ so $\sigma$ itself serves as an integration coordinate, with the time orientation fixed locally. Derivatives then act on smooth tests and densities. This gives smoothness to every order and the equation follows by smearing.

For a **single** packet, Cauchy-Schwarz for the positive kernel implies $W-z_i\otimes\bar z_i\ge0$. Add back the positive rank-one kernel of $2^{-1/2}A_i+i2^{1/2}B_i$. The antisymmetric part is unchanged because the two real factors are reciprocal. This gives
\[
 W^{(i)}=W-\tfrac12 A_i\otimes A_i+B_i\otimes B_i .
\]
Use the equal-weight average of these kernels over the finite packet list, then average the resulting covariance over axial rotations. Subtracting all full rank-one projections simultaneously could fail positivity. The averaged covariance $W_*$ is a positive bisolution with canonical commutator and a smooth change to $W$. It defines a Gaussian state directly. Complete complex test vectors modulo the zero norm with this two-point form and take the symmetric Fock space. For real tests the sum of creation and annihilation operators of the corresponding vectors has this covariance in the vacuum, and their commutator is the antisymmetric part of the form. This construction also explains why averaging the *covariances* suffices.

On the segment let $C_{ab}$ be the coincident mixed derivative of $W_*-W$. Before the rotation average it is
\[
 \frac1n\sum_{i=1}^{n}(-\tfrac12 dA_i\otimes dA_i+dB_i\otimes dB_i).
\]
In scaled coordinates $(L\delta)z_i\circ\Phi_\delta=W_\delta(\cdot,\chi_i)/n_i$. The real gradients of the right side have a uniform lower bound on their sum of squares by spanning and the upper bounds on $n_i$. Their imaginary gradients tend uniformly to zero by (3) and the lower bounds on $n_i$. Consequently for a constant $a_0>0$ and all sufficiently small $\delta$,
\[
 (\Phi_\delta^*C)(v,v)\le -\frac{a_0}{(L\delta)^2}|v|_{\rm Eucl}^2
 \quad\text{at every point of the segment, for every tangent vector }v. \tag{4}
\]
Rotations preserve this inequality because they act orthogonally on these coordinates. This is the dynamical channel. In particular it affects the longitudinal null derivative throughout a macroscopic affine interval. Its strength is unbounded under just the Hadamard requirement. The neighborhoods of validity can shrink with the packet width. No uniform timelike sampling bound is contradicted.

## 5. Conservation and a classical source solving the coupled equations

Use signature $-+++$. Here are details of the finite subtraction used to give a conserved stress. For the physical metric in §1 set $w=\operatorname{Re}(W_*-H_m)$, using physical transports and any sufficiently large $m$. Brackets denote coincidence, primed derivatives act at the second point and the indices are identified at coincidence. Let $S_{ab}=[\nabla_a\nabla_{b'}w]$. Define the per-field tensor
\[
 T^q_{ab}=S_{ab}-\tfrac12 g_{ab}S^c{}_c+
 \frac{2}{8\pi^2}g_{ab}[v_1].
\]
Higher truncations give identical values since added powers times logs have vanishing two-derivative coincidence limits. Smoothness follows by taking arbitrarily high truncations separately for each derivative. No additional finite curvature tensors are included.

To check conservation, differentiating a coincident symmetric biscalar differentiates both arguments. In the divergence of the first two terms the third derivatives with two indices on one side and one on the other cancel except $[\nabla_{b'}\Box_x w]$. This follows also by expanding in a normal frame at the coincidence point. From the transport calculation, up to terms whose value and first derivatives vanish at coincidence,
\[
 8\pi^2\Box_x H_m=2(D+\Box\sigma/2+1)v_1 .
\]
At coincidence $[\Box\sigma]=4$, its first derivatives vanish by normal coordinates and $[\nabla_{b'}\nabla^a\sigma]=-\delta_b^a$. Symmetry gives $[\nabla_{b'}v_1]=[\nabla_b v_1]=\nabla_b[v_1]/2$. Thus $[\nabla_{b'}\Box_xH_m]=2\nabla_b[v_1]/(8\pi^2)$, proving the displayed metric correction cancels the divergence. The same prescription defines the smooth finite reference stress $T^0$ of $W$. With trace reversal $\bar T_{ab}=T_{ab}-g_{ab}T^c{}_c/2$ in four dimensions,
\[
 \bar T^q=\bar T^0+C .
\]
All local counterterms have canceled from this difference.

Choose $\delta$ sufficiently small in (4). The smooth tensor
\[
 H_{ab}=\frac{1}{8\pi}R_{ab}(g)-N\bar T^q_{ab}
\]
is then **positive definite as a bilinear form** on the segment. Indeed the pullbacks of the fixed $R(g)$ and $\bar T^0$ are bounded there since the coordinate derivatives of $\Phi_\delta$ stay bounded, whereas $-N C$ dominates every bounded quadratic form by (4). By continuity $H$ is positive definite on an open neighborhood. Fix this $\delta$ and neighborhood. Take a copy of the coordinate neighborhood as target and prescribe a Riemannian metric $h_{IJ}$ there whose components as functions of the target coordinates are the components of $H$ in the original chart. This choice is made once. It may be continued outside a smaller compact region by a smooth cutoff to a Euclidean target metric, since positive definite matrices form a convex set.

Use four classical scalar coordinates $Y^I$ with action
\[
 -\tfrac12\int h_{IJ}(Y)g^{ab}\partial_aY^I\partial_bY^J\,d\mathrm{vol}_g .
\]
Take $Y$ equal to the identity map into the copied chart. The trace reversal of its stress is $Y^*h=H$, by varying the inverse metric in the action. Its null stress is strictly positive on nonzero null vectors. The map is equivariant under rotations, with invariant stress. We now have $G(g)=8\pi(T^{\rm cl}+NT^q)$ identically on this neighborhood. This also supplies the classical evolution equation. Direct differentiation gives
\[
 \nabla^a T^{\rm cl}_{ab}=h_{IJ}\partial_bY^I
 (\Box_g Y^J+\Gamma^J_{KL}(h)\partial_aY^K\partial^aY^L).
\]
The left side vanishes by the contracted Bianchi identity and the proved quantum conservation. Invertibility of $h$ and of the map differential forces the wave-map equation. Thus the compensating source comes from an ordinary local positive-kinetic action with fixed coefficients in this example. Its **design** depends on the selected solution. The two sources are both large in the narrow-packet limit, even where their total is zero.

### A causal physical domain

One may restrict the solution to a globally hyperbolic, causally convex diamond inside the positivity neighborhood. Use the fixed $\rho$ chart. Take endpoints on the axis slightly to the past and future of the segment by changing $T$ at fixed $Z$ by $-\eta,+\eta$ respectively. For small $\eta$ these displacements are timelike. All connecting causal curves stay in the compact cylinder by the speed bound. By (1), with $T$ as parameter,
\[
 (\dot Z)^2+|\dot X|^2\le1+C\rho(U^2+|X|^2).
\]
The limiting $q|X|^2 dV^2$ term only helps. Since $U=(T-Z)/\sqrt2$ and $Z-T$ is $O(\eta)$ at both ends, integration yields
\[
 E=\int ((\dot Z-1)^2+|\dot X|^2)\,dT\le4\eta+C\rho\int (U^2+|X|^2)\,dT .
\]
By integrating the derivatives from the first endpoint and using Cauchy-Schwarz, the last integral and the supremum of its integrand are bounded by a fixed constant times $\eta^2+E$. Choosing $\rho$ small at the outset absorbs the energy term. Thus all these curves stay within $O(\sqrt\eta)$ of the segment. The open chronological diamond lies inside the physical neighborhood for small enough $\eta$, contains the whole segment and is causally convex by transitivity of timelike with causal reachability. Subdiamonds with fixed interior endpoints are compact for the closed causal relation by the uniform coordinate speed bound and compactness of bounded Lipschitz curves on a fixed time interval. Causality passes to the limit by integrating against local timelike covectors, since the future cone is closed and convex. The temporal coordinate and compact subdiamonds give global hyperbolicity. Restriction therefore keeps the physical field commutator. Packet tests used to define the state need only belong to the larger auxiliary domain.

## 6. What remains to test in collapse

The local matching imposes the full Kerr induced metric and second fundamental form. The Hamiltonian and momentum constraints hold, and there is no shell. Even the full local past Einstein tensor vanishes where $s<0$. There the total stress vanishes by a tuned cancellation. A prescribed incoming state or a prescribed classical model can rule this out. The model says nothing about whether such a cancellation can persist over a macroscopic **spatial** slice or whether it is stable. A large boost, a very narrow transverse width, large individual stress, large variance and sensitivity to perturbations are all material concerns for effective theory. The frame bound tests only mean curvature.

For the specified scalar model the exact change in the null gravitational source on a fixed geometry from the packet replacement alone is $-4\pi L^2 N C_{\ell\ell}$. On a prescribed collapse solution all smooth derivative covariances relative to a reference must be controlled *on that same solution*, together with its classical and geometric terms. Compactness of the ray and smoothness imply a finite bound for a single chosen state. Equation (4) shows why they supply no useful universal numerical constant. A genuine collapse result needs quantitative control of which highly boosted correlations the incoming state and backreaction permit. This construction settles the local inference from the listed hypotheses and leaves the global collapse estimate open.
