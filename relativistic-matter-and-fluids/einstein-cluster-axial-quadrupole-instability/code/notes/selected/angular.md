# Angular and stress conventions for the selected-family arguments

**Analytical proposal, supplementary only.** The arguments in this directory are conditional and await specialist review. They are outside the evidence for the simulated single band. The lettered tags refer to the equations local to these notes.

The full cold domain proposal is in the [operator note](../operator.md). The following sections give the displacement and packet conventions needed here.

### 1. Fixed star and labelling

Write
\[
 ds^2=-\alpha^2dt^2+dx^2+r(x)^2d\omega^2,\qquad
 r_x=\sqrt{1-2u},\quad u=m/r,\quad
 w=r(\log\alpha)_r=\frac{u}{1-2u},\quad d=m_r=4\pi r^2\rho .
\]
Subscripts on background scalars denote differentiation. Normalize $x=0$ at the centre, $\alpha(\infty)=1$. Take
\[
 m=0\quad(r\le1),\qquad
 m=\frac{1331}{1536}(1-1/r)^2\quad(1<r<5),\qquad
 m=m(5-)\quad(r\ge5).
\]
The interior maximum of $u$ occurs at $3$ and equals $4(1331/1536)/27<1/6$. On the fixed interval $3\le r\le4$ both $u$ and $1-6u$ have strictly positive minima. The particular point $r_*=11/3$ has
\[
 u_*=\tfrac18,\qquad d_*=6u_*^2=\tfrac3{32},\qquad w_*=\tfrac16 .
\]
Indeed $d/u=2/(r-1)$ there and throughout the matter. The inner edge has vanishing density and the outer edge a nonzero density jump. In the coordinate $x$ the metric is $C^{1,1}$, smooth from each side. Its induced form and second fundamental form match across both edges. In Cartesian spatial coordinates $y=x n$ the coefficients and their first two weak spatial derivatives are bounded, the spatial metric $\gamma$ is uniformly elliptic, and $\alpha$ is bounded above and separated from zero. The central region is flat with constant lapse.

Use the unit radial vector $n\in S^2$, a unit direction $l\in T_nS^2$, and $b_0=n\times l$. The oriented triad is a point of $SO(3)$. Let $J$ generate the great-circle rotation $Jn=l,\ Jl=-n,\ Jb_0=0$. Angular covectors are identified using the **unit** sphere metric $\sigma$. On the occupied graph $z_0$ in spatial canonical phase space,
\[
 p_x=0,\qquad p_A=L_0 l_A,\qquad
 e=(1-w)^{-1/2},\quad L_0=re\sqrt w,\qquad
 \Omega=\alpha\sqrt w/r .
\]
Capitals $A,B$ are sphere indices. The transported particle measure in these labels is
\[
 dN_0=r^2(\rho/e)\,dx\,d\omega\,d\theta/(2\pi)
\]
where $\theta$ parametrizes $l$ at fixed $n$. Write $\langle\cdot\rangle$ for that normalized circle average. The Hamiltonian
$\mathcal H_0=\alpha\sqrt{1+p_x^2+L^2/r^2}$, $L=|p_A|_\sigma$, has $\mathcal H_{0,x}=0$ at fixed momenta on the graph. The flow is $\Omega J$ and preserves $dN_0$. The energy density is $\rho$, the radial pressure vanishes and $p_T=\rho w/2$. These supply the static radial Einstein equations and tangential conservation, hence also the angular equation. No shell of surface mass is present.

### 2. A closed evolution in both parities

Use spatial canonical coordinates $z=(q^i,p_i)$ and $X_H=(H_p,-H_q)$. A tangent vector $Y$ along $z_0$ displaces the phase points, with radial components $X=\delta x$, $P=\delta p_x$. Its field $Y(t,x,n,l)$ is evaluated at the *current unperturbed phase*, so the material derivative on coordinate components is $\mathcal D=\partial_t+\Omega J$. One may add a fractional variation $a_N$ in the number attached to a label. For a test observable $\varphi$ the particle variation is
\[
 \delta f(\varphi)=\int(a_N\varphi(z_0)+d\varphi(z_0)Y)\,dN_0 .
\]
Here $f$ denotes the canonical number measure. This tangent class allows variation of the orbit plane, of $L$, and of radial momentum. Equivalences by relabelling can be retained as redundant variables. We will also use the smaller invariant class $a_N=0$ with $Y$ in the closure of restrictions of Hamiltonian vector fields.

For a spacetime metric variation $h$, set $H=h-g\,\operatorname{tr}_g h/2$ and $C_\nu=\nabla^\mu H_{\mu\nu}$. At any fixed spatial covector take $p_t=-\mathcal H_0$, $p^\mu=g^{\mu\nu}p_\nu$, $p^t>0$. The Hamiltonian variation from differentiating the mass shell is
\[
 k=-\frac{h_{\mu\nu}p^\mu p^\nu}{2p^t}.
\]
The complete kinetic block is
\[
 \mathcal D a_N=0,\qquad
 \mathcal D Y=(d X_{\mathcal H_0})(z_0)Y+X_k(z_0). \tag{A1}
\]
Differentiate in the ambient chart **before** restriction. The coordinate change terms on the two sides of the tangent equation agree by the chain rule. In particular taking a radial derivative along $L=L_0(x)$ here would give a different operator. Differentiating the pairing with $\varphi$ yields the canonical linear Vlasov transport equation, including the metric force.

Here is an explicit weak stress rule that also fixes the lower order terms. For contravariant tests $\phi^{\mu\nu}$, pair stress **components** against $d^3q$ in a chart. Put
\[
 W_{\mu\nu}=\frac{p_\mu p_\nu}{\sqrt{-\det g}\,p^t},\qquad
 \int\phi^{\mu\nu}\delta T_{\mu\nu}\,d^3q
 =\int \left(a_N\phi W+d_z(\phi W)Y+\phi\,\delta_g W\right)dN_0. \tag{A2}
\]
On the right use contraction and evaluation on $z_0$. In $\delta_gW$ vary $p_t$ by $-k$, keep $p_i$ fixed and differentiate the displayed weight, including $p^t$ and the volume. Test densities absorb chart Jacobians. This is the derivative of the mass-shell integral on a slice, since one particle contributes the covariant product divided by the coordinate four-volume factor and its time velocity.

Write $\mathcal E=\delta G[h]-8\pi\delta T$. The reduced field equations and Cauchy constraints are
\[
 \mathcal E_{\mu\nu}=\nabla_{(\mu}C_{\nu)}-\tfrac12 g_{\mu\nu}\nabla^\beta C_\beta,\qquad
 C|_0=0,\qquad N^\mu\mathcal E_{\mu\nu}|_0=0,\qquad N=\alpha^{-1}\partial_t .
 \tag{A3}
\]
Parentheses denote the average. For explicit evaluation set
$Q^\lambda_{\mu\nu}=g^{\lambda\beta}(\nabla_\mu h_{\beta\nu}+\nabla_\nu h_{\beta\mu}-\nabla_\beta h_{\mu\nu})/2$,
$S_{\mu\nu}=\nabla_\lambda Q^\lambda_{\mu\nu}-\nabla_\nu Q^\lambda_{\mu\lambda}$ and
$\delta G=S-h\,R/2-g(g^{\mu\nu}S_{\mu\nu}-h^{\mu\nu}R_{\mu\nu})/2$.
Thus (A1)–(A3) specify all coefficients without an equation of state. The principal part of $\delta G$ after removing the gauge terms is $-\Box_g H/2$.

Take the range of $5\int_{SO(3)}\overline{\chi_2(k_0)}U(k_0)\,dk_0$, using Haar probability and simultaneous rotations of positions, momenta and tensor indices. All blocks commute with this projection. An explicit finite reduction uses the components of a constant trace-free symmetric Cartesian tensor in the triad, contracted against a basis of the five trace-free symmetric matrices. Varying both tensors spans the scalar degree-two matrix coefficients on $SO(3)$. For phase vectors take components in the rotating frame, using the sphere connection to separate angular position and momentum variations. Their scalar coefficients have the same finite expansion. On spacetime tensors one can instead use the ordinary scalar, vector and tensor harmonics of degree two. Thus $J$ and angular differentiations between the requisite coefficient spaces are bounded on the annulus. There is no angular closure approximation.

### 3. Material edges and the energy realization

On the graph let $K=p^\sharp/e$, so $K^\mu=(1/\alpha,0,\sqrt w\,l^A/r)$ and $K^2=-(1-w)$. The only radial derivative of a matter unknown in (A2) is
\[
 \delta T=-\partial_x F+T_{\rm reg},\qquad
 F_{\mu\nu}=\rho\langle K_\mu K_\nu X\rangle . \tag{A4}
\]
Extend $F$ by zero in both vacua. For example the $x$-displacement term is obtained by integration by parts on the derivative of $\phi$ alone. In the remainder the radial derivative acts on $W$ at fixed momenta. In Cartesian components the same principal term is $-\partial_i(n_i F)$ up to bounded zeroth order terms. All angular derivatives in the projected stress rule are bounded. In particular $T_{\rm reg}$ is bounded in $L^2$ by the particle norm below and the local metric norm.

With jumps taken in the direction of increasing $x$, the transmission conditions for piecewise regular fields are
\[
 [H]=0,\qquad [\partial_x H-16\pi F]=0 . \tag{A5}
\]
Time and angular derivatives of the continuous trace agree. Indeed the derivative of a delta in (A3) has no matter counterpart and the delta coefficient on the two sides is $-[\partial_x H]/2=-8\pi[F]$. Also $F_{x\mu}=0$, so no jump in the gauge divergence is forced. At the inner edge the bounded-displacement contribution vanishes. At the outer edge it depends on velocity direction. There is no particle boundary datum to supply since the unperturbed flow runs along each edge. Use the interior limit of (A1) when it exists. In the energy completion (A4)–(A5) are imposed by the distributional equation, without asking for point traces of $L^2$ displacements.

For a common normal displacement $\xi$ one gets $F=\xi T$ at the interface. In Gaussian normal background coordinates, $[\partial_x^2g_{ab}]=-16\pi[T_{ab}-g_{ab}\operatorname{tr} T/2]$ for tangential indices $a,b$ by the Ricci equation. Trace reversing (A5) gives $[\partial_x h_{ab}]+\xi[\partial_x^2g_{ab}]=0$. These are the linearized induced-metric and extrinsic-curvature matching conditions, since terms involving derivatives of $\xi$ and continuous first jets cancel in the jump. With different displacements for different $l$, a common material hypersurface is generally lost. Equation (A4) pushes each stream separately. The resulting delta in the variation represents the moving volume cutoff. It introduces no independent surface material or reflecting force.

Use the norm
\[
 \|U\|_{\mathcal X}^2=
 \|H\|_{H^1(\mathbb R^3_y)}^2+
 \|\alpha^{-1}H_t\|_{L^2(\mathbb R^3_y)}^2+
 \int(|Y|^2+|a_N|^2)\,dN_0 . \tag{A6}
\]
Here $U$ is the Cauchy state. Use component norms in Cartesian coordinates and any smooth positive bundle norm on the compact occupied phase region. In particular do not divide the angular momentum variation by $L_0$ near its zero. Trace reversal is boundedly invertible in this metric norm. On each closed annulus away from the centre, finite angular degree and the one-dimensional Sobolev estimate also control the supremum of $h$. Smooth centre regularity is replaced in the completion by whole-space energy regularity.

Radiation is specified as Cauchy data. On the exterior the allowed initial fields are restrictions of the global $H^1\times L^2$ data satisfying the vacuum constraints and gauge with (A5) in the sense above. In particular the incoming characteristic combination $\alpha^{-1}H_t+\partial_x H$ belongs to $L^2(r^2dx\,d\omega)$ in Cartesian components there. This includes incoming waves already on the slice. No boundary forcing is supplied at spatial infinity. The packets below have identically zero exterior initial data. This choice makes no assertion about absence of radiation on the entire past null infinity of a two-sided development.

**Energy estimate and domain.** Introduce
\[
 V=\alpha^{-1}H_t,\qquad W_i=\partial_i H-16\pi n_i F .
\]
These $W_i$ are derivative variables, distinct from the mass-shell weight in (A2). Interpreting $n_iF=0$ in vacuum, the equivalent first-order system has
\[
 H_t=\alpha V,\quad
 (W_i)_t=\partial_i(\alpha V)-16\pi n_iF_t,\quad
 V_t=\alpha\gamma^{ij}\partial_iW_j+\mathcal B(H,V,W,Y,a_N).
 \tag{A7}
\]
Here $\mathcal B$ is obtained by substitution in (A2)–(A4), with $\partial_iH=W_i+16\pi n_iF$. Equivalently it is the reduced wave right side for $V_t$ minus the displayed principal term. To check boundedness, $\gamma^{ij}n_j=n_i$ cancels the entire derivative of the radial moment. Derivatives of $n_i$ and basis coefficients there occur only off the centre. Christoffel coefficients and background curvature are bounded. Cauchy–Schwarz bounds the map $Y\mapsto F$ into spatial $L^2$ since $\rho$ is bounded and the occupied radii are compact away from zero. Conversely spatial $L^2$ fields evaluated along the graph have bounded particle $L^2$ norm. In $F_t$ use (A1), which after projection has no spatial derivative of a particle unknown, and only first derivatives of $H$. This also proves boundedness of the kinetic block on the enlarged space. The use of the ambient Hamiltonian, smooth at zero tangential covector, avoids a spurious singular coefficient at the inner edge.

The wave principal block is symmetric hyperbolic, with spatial derivative variables weighted by $\gamma^{ij}$ and $V$ by the identity. Its coefficients are Lipschitz. The whole-space $L^2$ evolution and energy estimate follow from the [symmetric-system energy and existence theorem in Métivier, Chapter 4, §§4.1–4.4](https://www.math.u-bordeaux.fr/~gmetivie/NotesPisaChap4.pdf). The principal flow preserves the angular projection. Adjoin zero principal evolution on the particle space and incorporate the bounded terms by Duhamel iteration in both time directions. The identity defining $W_i$ propagates by the first two equations, cutting out a closed compatible subspace. This yields a strongly continuous group with $\|S_{\rm red}(t)\|\le C e^{C|t|}$ in (A6). An inhomogeneous first-order error costs its time integral times this bound. The generator on any closed invariant subspace used here has domain the states for which the difference quotient converges in (A6). Equivalently in the enlarged variables use the distributional first-order operator with output in the enlarged $L^2$ space and restrict to the invariant subspace. For this equivalence a state with such output $f$ evolves as $U+\int_0^t S_{\rm red}(s)f\,ds$ by weak uniqueness. The difference-quotient definition alone suffices below.

**Constraint propagation.** The linearization of the contracted Bianchi identity has the same connection and index variation terms as that of stress conservation because the background solves Einstein's equations. The latter conservation follows by testing (A1)–(A2) against a derivative of a spacetime covector. For a single unperturbed geodesic the integrand $p^\mu p^\nu\nabla_\mu\phi_\nu/p^t$ is $d(p^\nu\phi_\nu)/dt$. Its variation is again a total derivative by the tangent geodesic equation, with the transported weight term also a total derivative. Integrate in time and labels. This argument includes the endpoint terms of (A4) and uses the metric variation of the stress weight. Hence $\nabla^\mu\mathcal E_{\mu\nu}=0$ distributionally. The Bianchi calculation for $C^{1,1}$ background follows by local mollification of the background and variation, keeping the divergence in weak form. The connection converges locally uniformly, the curvature converges in every finite local $L^p$ with a uniform bound, and the linearized curvature terms with two derivatives of $h$ can be integrated once against the differentiated test. Likewise the varied geodesic test needs only bounded background second derivatives almost everywhere on the volume labels and first derivatives of $h$ in particle $L^2$.

Taking the divergence in (A3) gives $\Box C_\nu+R_\nu{}^\mu C_\mu=0$. In an orthonormal normal frame, once $C|_0=0$, the normal components on the right of (A3) equal half the corresponding normal derivatives of $C$. Thus both Cauchy data vanish. In energy regularity $C\in C_t L^2$, $C_t\in C_t H^{-1}$ by the reduced equation, and the normal Einstein constraints are continuous into $H^{-1}$. To see uniqueness at this order, integrate the constraint wave twice in time with zero initial data. The primitive $Z=\int_0^t(t-s)C(s)\,ds$ satisfies the same static equation, with $Z,Z_t,Z_{tt}$ continuous in $L^2$. The spatial elliptic principal operator in divergence form applied to $Z$ is continuous into $H^{-1}$, since first-order coefficients are Lipschitz and the potential bounded. This gives $Z\in C_tH^1$. Indeed spatial smoothing has commutator $[J_\varepsilon,a]\partial_i Z$ bounded in $L^2$ by $C\|\nabla a\|_\infty\|Z\|_2$ by integrating the mollifier by parts. Test the smoothed elliptic equation against the smoothed field for a uniform gradient estimate, also on time differences. Energy uniqueness gives $Z=0$, hence $C=0$. This proves invariance of the closed constrained state space.

One can further restrict to the closure of Hamiltonian displacements in the particle factor with $a_N=0$. Homogeneous tangent propagation pushes forward the generating Hamiltonian by the background canonical flow, using a smooth extension from the matter side of each endpoint. The circular graph is invariant and the extension agrees on it to the required one-sided order, almost everywhere in the labels. For each fixed finite time the extended flow is defined near the compact graph. The forcing $X_k$ also lies in this closure by spatial $H^1$ approximation of $h$ with smooth fields. Duhamel's formula proves invariance. Below $S(t)$ denotes the constrained group on this smaller space in odd degree two.

### 4. Local odd dynamics with metric response

The next computation retains the part of the metric radial derivative that survives in localized packets. Its justification for actual solutions occupies §§5–6. On such packets $h$ is small in $L^2$, whereas
\[
 h_x=16\pi(F-g\,\operatorname{tr}F/2)+o_{L^2}(1). \tag{A8}
\]
Consider a leading displacement with radial components $X,P$ and angular change a phase shift $\zeta$ along the same great circle, leaving $L$ unchanged. In ambient sphere coordinates this means $\delta n=\zeta l$, $\delta(p_A)^\sharp=-L_0\zeta n$ as a variation of the embedded angular vector. To leading order (A1) reduces to
\[
 \mathcal D X=A P,\qquad
 \mathcal D P=-\mathcal H_{0,xx}X+\tfrac{\alpha e}2 h_x(K,K),\qquad
 \mathcal D\zeta=\mathcal H_{0,Lx}X,\qquad A=\alpha/e .
 \tag{A9}
\]
Indeed $k=-\alpha e h(K,K)/2$ on the graph. Away from the radial force all its derivatives needed for the Hamiltonian vector field cost only $h$ and its angular derivatives. Also $\mathcal H_{0,p_xL}=0$ there. A change of angular speed at fixed $L$ induces precisely the phase variation in (A9).

At fixed $L$, differentiating
$\mathcal H_{0,x}=\mathcal H_0(r_x/r)(w-L^2/(r^2+L^2))$ at $p_x=0$ gives
\[
 A\mathcal H_{0,xx}
 =\frac{\alpha^2(d+u-6u^2)}{r^2(1-2u)}
 =\Omega^2(1-6u+d/u).
\]
In the force use $K\cdot K'=-1+w\cos\vartheta$ for angular separation $\vartheta$ and trace reverse **before** contracting. Thus
\[
 \mathcal D^2 X+\Omega^2(1-6u+d/u)X
 =4\pi\alpha^2\rho\,
 \left\langle \big(1+2w-4w\cos\vartheta+w^2\cos 2\vartheta\big) X'\right\rangle .
 \tag{A10}
\]
Here primes in the average indicate the other direction. The kernel is $2[(1-w\cos\vartheta)^2-(1-w)^2/2]$. For direction-independent spherical motion the response subtracts exactly $d/u$ in frequency units $\Omega^2$, recovering the ordered stiffness. Keeping only this average would remove the effect below.

Choose a nonzero constant real symmetric trace-free tensor $T$ in three dimensions. Use
\[
 D=T(n,b_0),\qquad E=T(l,b_0),\qquad JD=E,\qquad JE=-D .
\]
Under inversion $(n,l,b_0)\mapsto(-n,-l,b_0)$ these are odd. They have total degree two since they depend equivariantly and linearly on $T$. At fixed $n$, $D$ has circle frequency one and $E$ frequency two. The two cosine convolutions have eigenvalue $1/2$ on their matching frequency and zero on the other. In units of $\Omega^2$ the two diagonal stiffnesses after moving the response to the left are
\[
 a=1-6u,\quad b=a+d/u+2d,\qquad c=a+d/u-dw/2.
\]
Use the ansatz $X=e^{s\Omega t}(A_DD+A_EE)$ at one frozen radius. The matrix from (A10) is
\[
 \begin{pmatrix}s^2+b-1&-2s\\2s&s^2+c-1\end{pmatrix}.
 \tag{A11}
\]
At $r_*$ one has $a=1/4>0$, $b=19/16$, $c=127/128$. Therefore
\[
 f(z)=(z+3/16)(z-1/128)+4z
\]
is negative at zero, positive at $1/128$ and strictly increasing for $z\ge0$. Fix its positive root $z=s^2$, $s>0$. A null vector at this point is $(2s,s^2+3/16)$. Set $\Lambda=s\Omega_*>0$. More generally a sufficient local condition for a positive root is $b>1>c$, or
\[
 \frac{6u^2}{1+2u}<d<\frac{6u^2}{1-u w/2}.
\]
It is the coupling between the two transported angular components that matters. The positive radial stiffness alone does not determine the sign of this determinant.

### 5. From a frozen root to admissible data

Let $\chi_\eta$ be a real smooth radial packet of unit $L^2(dx)$ norm, supported on $|x-x_*|<\eta$. For example rescale a fixed compact test by $\eta^{-1/2}$. Its $L^1$ norm is $O(\sqrt\eta)$. Throughout, use auxiliary cutoffs compactly inside $3<r<4$, with successively larger supports as necessary. All coefficient and derivative estimates here are on a fixed compact subset of that open interval. Write $o(1)$ for convergence in the stated energy or $L^2$ norm as $\eta\to0$. Work first at time zero with
\[
 X=\chi_\eta(2sD+(s^2+3/16)E),\quad
 P=A_*^{-1}(\Lambda+\Omega_*J)X,\quad
 \zeta=(\Lambda+\Omega_*J)^{-1}\mathcal H_{0,Lx,*}X . \tag{A12}
\]
The inverse exists since $J^2=-1$ on this pair. Let $Y^0$ be the displacement just specified with no weight change. Its norm is bounded above and separated from zero. In (A9) with $\partial_t=\Lambda$ and just the leading term of (A8) inserted, the errors cost $O(\eta)$ by smooth variation of the coefficients, because no radial derivatives of these three functions occur.

**Hamiltonian correction.** The leading ansatz need not itself be canonical. In a neighborhood of the graph use $l=p_A^\sharp/L$ and a generating function
\[
 G_{\rm can}=g_0(x,n,l)+p_x X+(L-L_0(x))\zeta ,
 \qquad
 g_0=\beta(x)\int_{x_{\rm left}}^x (L_0'\zeta-P)(y,n,l)\,dy .
 \tag{A13}
\]
Take $\beta=1$ near the packet and zero outside a fixed slightly larger set. Extend by smooth phase cutoffs identically one near the relevant graph. Here $L_0>0$ uniformly on that support. The Hamiltonian field restricted to the graph has radial position variation exactly $X$, radial momentum variation $P+O(\sqrt\eta)$ in $L^2$, and the required angular variation up to $O(\sqrt\eta)$. Indeed $X_L$ on the angular phase space generates unit-speed great-circle motion, while all angular derivatives of $g_0$ are $O(\sqrt\eta)$. Denote this corrected field by $Y^\eta$. It arises by differentiating an actual family of canonical pushes of the positive measure. Its $F$ is unchanged. No nonlinear constraint-solving statement is needed for this tangent argument.

**Metric correction.** The localized stress has a derivative of size potentially much larger than one. Integrating just its leading derivative once obtains (A8), but leaves an order-one wave residual. The following second correction removes that residual. Use fixed spherical coordinate tensor components in a smooth angular harmonic basis. At $\partial_t=\Lambda$, equations (A2)–(A3) on the compact interval have exactly the form
\[
 H''-16\pi F'+B_1(x)H'+B_0(x)H+B_2(x)Y=0 , \tag{A14}
\]
where primes now denote $\partial_x$. The matrices are smooth and bounded on the interval. This follows by multiplying the reduced equation by $-2$, since $g^{xx}=1$, $g^{xt}=g^{xA}=0$, and applying (A4). The signs of the $B_j$ are fixed by placing all terms on this left side. Here $B_2$ includes angular integration, and $a_N=0$.

For an input $f$ supported in a fixed smaller interval let $I f$ be its primitive from the left multiplied by a smooth cutoff equal to one on the support. Then $\|I f\|_\infty\le C\|f\|_1$ and $(I f)'-f$ has $H^1$ norm at most $C\|f\|_1$ since the cutoff derivative is disjoint from the support. Use nested cutoffs for repeated applications. Define
\[
 W_{\rm corr}=-I(B_1\,16\pi F+B_2Y^0),\qquad
 H^\eta=I(16\pi F+W_{\rm corr}),\qquad H_t^\eta=\Lambda H^\eta .
\]
Thus $H^\eta$ and $H_t^\eta$ are $O(\sqrt\eta)$ in $L^2$ and $\partial_x H^\eta=16\pi F+O_{L^2}(\sqrt\eta)$. In (A14), $W_{\rm corr}'$ cancels both order-one terms, up to cutoff errors and the small change $Y^\eta-Y^0$. The residual is $O(\sqrt\eta)$ in $L^2$. No derivative of the angular or momentum correction enters the radial moment. In (A1) the residual at $\partial_t=\Lambda$ is also $O(\sqrt\eta)$ by (A8)–(A12). In particular $h$ in (A8) is obtained from $H^\eta$ by trace reversal. For the trial history $e^{\Lambda t}(H^\eta,H_t^\eta,Y^\eta)$ the first-order residual in (A7) has the same smallness on every fixed time interval. In the $W_i$ equation the extra error is the bounded radial moment of the kinetic residual. Denote the trial state at time zero by $\widetilde U_\eta$. It solves the reduced system up to small errors but we have not imposed the constraints yet.

**Exact initial constraints.** The following correction is small in energy. Its derivatives may be large, so we apply the evolution estimate directly to its initial norm. For odd degree two the fields have only $tA,xA$ and trace-free axial $AB$ components, with no spacetime trace. Scalar and radial constraints vanish by parity. Write $\beta_A=h_{tA}$ here for the shift perturbation and use
\[
 k_{ij}^{\rm ADM}=\frac{D_i\beta_j+D_j\beta_i-\partial_t h_{ij}}{2\alpha},
\]
with spatial connection $D_i$. This is the extrinsic curvature variation with zero trace. Denote its components by $k_{ij}^{\rm ADM}=k_{ij}^{s}$. The momentum density is $j_i=-N^\mu T_{\mu i}=(\sqrt{\det\gamma})^{-1}\int p_i f\,d^3p$ in canonical density notation, with the unit normal varied together with the metric. Its odd variation is independent of the metric velocity and shift, and the spatial volume variation vanishes. Hence
\[
 \delta j_A=-r^{-2}\partial_x(r^2 j_A^X)+j_A^{\rm lo},\qquad
 j_A^X=\rho r\sqrt w\langle l_A X\rangle=-F_{tA}/\alpha .
\]
The remaining terms are angular derivatives and angular momentum changes from the push, with $\|j^{\rm lo}\|_{L^1(dx)}=O(\sqrt\eta)$ in angular coefficients. The single nontrivial momentum equation, writing $\mathring D$ for the unit sphere connection, is
\[
 \partial_x(r^2k^s_{xA})+\mathring D^B k^s_{BA}
 =8\pi r^2\delta j_A . \tag{A15}
\]
Indeed the two angular connection cross terms in $D_i(k^s)^i{}_A$ cancel by symmetry. For the trial fields $k^s_{AB}=O_{L^2}(\sqrt\eta)$ and
$k^s_{xA}=-8\pi j_A^X+O_{L^2}(\sqrt\eta)$ from the derivative of the shift. The latter sign is necessary.

First adjust $k^s_{AB}$ by a compact smooth term of order $O(\sqrt\eta)$ so that the integral in $x$ of $8\pi r^2 j_A^{\rm lo}-\mathring D^B k^s_{BA}$ is zero. Indeed on a divergence-free axial degree-two vector $Z_A$, $\mathring D^B\mathring D_{(B}Z_{A)}=-2Z_A$ by the unit sphere curvature and $\mathring\Delta Z_A=-5 Z_A$. Multiply this tensor inverse by a radial bump of integral one. Then set exactly
\[
 k^s_{xA}=-8\pi j_A^X+
 r^{-2}\int_{x_{\rm left}}^x(8\pi r^2 j_A^{\rm lo}-\mathring D^B k^s_{BA})\,dy
\]
with all radial coefficients in the integrand evaluated at $y$. This is compactly supported, solves (A15), and changes the trial curvature by $O_{L^2}(\sqrt\eta)$. Solve the definition of $k^s$ for the new spatial metric velocities, keeping the initial metric fixed. Finally $C_A=0$ determines $\partial_t h_{tA}$ with coefficient $-\alpha^{-2}$. The only radial derivative there acts on $h_{xA}$ whose leading $F_{xA}$ vanishes. Hence this correction too is $O_{L^2}(\sqrt\eta)$. All other components of $C$ vanish by parity. We have constructed **exact constrained** compact interior data $U_\eta$ with
$\|U_\eta-\widetilde U_\eta\|_{\mathcal X}=O(\sqrt\eta)$.
