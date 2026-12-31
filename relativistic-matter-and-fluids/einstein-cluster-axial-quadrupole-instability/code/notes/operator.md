# The cold odd quadrupole as a constrained evolution

**Analytical proposal.** All twelve lemmas in this note are parts of a proposed argument. The local matrix, scalar computations and formal implications can be checked separately. Lemma numbers and equation tags are local to this supplement.

This note specifies one Hilbert space, its generator and the relation between the spectrum and the two radial columns. The state keeps the particle displacements, including possible relabellings. The class uses no separate number variation. The estimates concern the cold graph only. The argument below is a mathematical derivation for expert review. It has not been checked by an independent human specialist.

Throughout, $x$ is proper distance, $y=xn$ is the spatial Cartesian chart and $x_5=x(5)$. A prime is $\partial_x$. Use the background
\[
 ds^2=-\alpha^2dt^2+dx^2+r^2d\omega^2,\quad
 r'=k=\sqrt{1-2u},\quad u=m/r,\quad d=m_r,\quad
 \alpha'/\alpha=kw/r,\quad w=u/k^2,\quad \alpha(\infty)=1 .
\]
The mass is $0$ for $r\le1$, $K_0(1-1/r)^2$ for $1<r<5$ with $K_0=1331/1536$, and $16K_0/25$ for $r\ge5$. Thus $u\le4K_0/27<1/6$, $0\le d\le8K_0/27<1$, $x\asymp r$, and $\alpha$ is bounded above and separated from zero. The first derivatives of $r,\alpha$ are continuous at the edges, with bounded one-sided second derivatives. In $y$, the spatial metric $\gamma$ and inverse are uniformly elliptic with bounded derivatives through weak order two. Indeed the radial and tangential metric factors are $1,(r/x)^2$ and both are one in the core. Christoffel coefficients and curvature tend to zero in this chart at infinity.

Let $l$ be a unit tangent to the unit sphere at $n$, $b_0=n\times l$, and let $J$ generate the rotation $Jn=l,\ Jl=-n,\ Jb_0=0$. On $1<r<5$ use
\[
 v=\sqrt w,\quad e=(1-w)^{-1/2},\quad L=rev,\quad
 \Omega=\alpha v/r,\quad A=\alpha/e,\quad
 \rho=d/(4\pi r^2),\quad N=r^2\rho/e .
\]
The occupied phase points have covectors $p_x=0,\ p_A=L l_A$ on the unit sphere, with number measure $dN_0=N\,dx\,d\omega\,d\theta/(2\pi)$, where $\theta$ parametrizes $l$. Denote this graph by $z_0$ and the circle mean by $\langle\cdot\rangle$. Write $\mathcal H_0=\alpha\sqrt{1+p_x^2+|p_A|^2/r^2}$. Its radial derivative at fixed covectors vanishes on the graph. The flow $\Omega J$ preserves $dN_0$. The stress has energy density $\rho$, zero radial pressure and $p_T=\rho w/2$. These follow from $\langle l_A l_B\rangle=\sigma_{AB}/2$ for the unit sphere metric $\sigma$. They give the static Einstein equations for $m$ and $\alpha$ displayed above. Radial stress conservation holds since $\rho\alpha'/\alpha=2p_T k/r$ even across the jump, where radial pressure is identically zero. The angular equation follows by the radial Bianchi identity since $r'>0$. The background has no surface layer.

Use the odd degree-two projection throughout. It is the product of the parity projection with the normalized $SO(3)$ character projector $5\int \overline{\chi_2(R)}U(R)\,dR$, rotating *all* tensor and phase indices. On scalars of the oriented frame $(n,l,b_0)$ the degree-two matrix coefficients are the entries of the rotated symmetric trace-free tensor $T$. For each $T$ only
\[
 D=T(n,b_0),\qquad E=T(l,b_0),\qquad JD=E,\quad JE=-D
\]
are odd under $(n,l)\mapsto(-n,-l)$. For phase vectors take components in the moving frame, using the sphere connection to separate angular position and covector tangents. Tensor products with these finite component frames still have finite angular expansion at fixed degree. In particular all angular derivatives needed on the shell are bounded between the corresponding finite dimensional spaces. Below, $H^s$ and $L^2$ for fields use Cartesian components on $\mathbb R^3_y$. All spaces may be complexified.

## 1. Operator and edge

Use $b_{\mu\nu}$ for the metric variation, $H=b-\tfrac12g\,\mathrm{tr}_g b$ for its trace reversal and $c_\nu=\nabla^\mu H_{\mu\nu}$ for gauge divergence. In this sector the trace is zero. Use $Y_{\rm ph}$ for a phase tangent with radial components $X,P$. Its norm is the $L^2(dN_0)$ norm of $X,P$ and the two angular position and two covariant momentum components, with the unit-sphere metric. In particular angular momentum tangents are measured without division by $L$. Denote this particle space by $\mathcal P$.

For phase variables $(q^i,p_i)$ write $X_F=(F_p,-F_q)$. At fixed spatial covector $p_t=-\mathcal H_0$ the perturbed Hamiltonian is $\delta\mathcal H=-b_{\mu\nu}p^\mu p^\nu/(2p^t)$ by mass-shell differentiation. The tangent equation in coordinate components is
\[
 \partial_t Y_{\rm ph}=\mathcal G(H,Y_{\rm ph})
 :=-\Omega JY_{\rm ph}+(dX_{\mathcal H_0})Y_{\rm ph}+X_{\delta\mathcal H},
 \qquad \text{evaluated on }z_0.                                      \tag{F1}
\]
Ambient derivatives precede evaluation. In a moving frame the derivative of the frame is included. This is obtained by differentiating Hamilton's equations along each orbit with the tangent evaluated at its current unperturbed phase.

For a compact test $\phi^{\mu\nu}$ pair stress components against $d^3q$ in a spatial coordinate chart. With $W_{\mu\nu}=p_\mu p_\nu/(\sqrt{-g}\,p^t)$ their variation is
\[
 \int \phi^{\mu\nu}\delta T_{\mu\nu}\,d^3q
 =\int \{d_z(\phi^{\mu\nu}W_{\mu\nu})Y_{\rm ph}
        +\phi^{\mu\nu}\delta_g W_{\mu\nu}\}\,dN_0 .                  \tag{F2}
\]
The variation $\delta_g$ holds $p_i$ fixed and varies $p_t$ by $-\delta\mathcal H$. This rule differentiates the number pushforward times the mass-shell weight. It also specifies the stress for nonsmooth displacements by duality.

Define $\mathcal E=\delta G[b]-8\pi\delta T$ and
\[
 B(c)_{\mu\nu}=\nabla_{(\mu}c_{\nu)}-\tfrac12g_{\mu\nu}\nabla^\sigma c_\sigma,\qquad
 \mathcal R(H)=\delta G[b]-B(c)
       +\tfrac12(-\alpha^{-2}\partial_t^2 H+\partial_i(\gamma^{ij}\partial_jH)).
\]
The reduced equation is $\mathcal E=B(c)$. For clarity, $\delta G$ is calculated from
\[
 Q^\ell_{\mu\nu}=\tfrac12g^{\ell j}(\nabla_\mu b_{\nu j}+\nabla_\nu b_{\mu j}-\nabla_j b_{\mu\nu}),\quad
 S_{\mu\nu}=\nabla_\ell Q^\ell_{\mu\nu}-\nabla_\nu Q^\ell_{\mu\ell},\quad
 \delta G=S-bR/2-g(g^{\mu\nu}S_{\mu\nu}-b^{\mu\nu}R_{\mu\nu})/2 .
\]
Here the contracted indices in $Q$ are spacetime indices. Collecting second derivatives gives $B(c)-\Box_g H/2$ at principal order, by commuting the two derivatives of the divergence. The commutators contribute curvature times the field. Thus $\mathcal R$ has at most first derivatives, with bounded coefficients tending to zero at spatial infinity.

### Lemma 1. Moment and transmission

Put $K=p^\sharp/e$ on the graph and $F_{\mu\nu}=\rho\langle K_\mu K_\nu X\rangle$, extended by zero. In Cartesian components
\[
 \delta T=-\partial_i(n_iF)+T_0,\qquad
 \|F\|_2+\|T_0\|_2+\|\mathcal G(H,Y_{\rm ph})\|_{\mathcal P}
 \le C(\|Y_{\rm ph}\|_{\mathcal P}+\|H\|_{H^1(\text{shell})}).
\]
Piecewise regular reduced solutions transmit $[H]=0$ and
$[\partial_x H-16\pi F]=0$ with outside minus inside traces at $x_5$ and at the inner edge.

**Proof.** In (F2), the derivative of the test along the radial shift gives the displayed divergence. In proper spherical coordinates the factor of $r^2$ in $dN_0$ cancels the area factor in $\sqrt{-g}$, and $p^t=e/\alpha$. Changing bases differentiates only smooth coefficients on the shell. Every other derivative of a test is angular and can be evaluated on the finite harmonic projection. All weight derivatives are bounded there since they use the ambient covector. For a moment, $\rho^2|\langle f\rangle|^2\le\|\rho\|_\infty\rho\langle|f|^2\rangle$. Conversely evaluation of a spatial $L^2$ function costs a bounded factor since $N$ is bounded on a compact annulus away from the origin. These facts give the estimate including (F1). The singular part of the spatial wave row is $-\partial_x(\partial_x H-16\pi F)$ in a normal chart. Its derivative of a delta requires $[H]=0$ and its delta requires the flux jump stated above. For general energy data only the distributional divergence is used. At $x_5$ the jump in $F$ can be nonzero, but $F_{x\mu}=0$. There is no independent particle boundary condition since the flow stays at constant radius. $\square$

### Lemma 2. Reduced generator and two-sided energy estimate

On $\mathcal X=H^1\oplus L^2\oplus\mathcal P$ write $V=\alpha^{-1}H_t$ and
$W_i=\partial_i H-16\pi n_i F$. The reduced generator is
\[
 \mathcal A_0(H,V,Y_{\rm ph})=
 (\alpha V,\ \alpha\partial_i(\gamma^{ij}W_j)+\alpha(16\pi T_0-2\mathcal R),\
       \mathcal G(H,Y_{\rm ph})) ,                                      \tag{F3}
\]
where $H_t=\alpha V$ in $\mathcal R$. Its domain consists exactly of the states with $V\in H^1$ and $\partial_i(\gamma^{ij}W_j)\in L^2$ in distributions. It generates a strongly continuous group. In the equivalent norm
\[
 \|U\|_*^2=\|H\|_2^2+\|V\|_2^2+\int\gamma^{ij}W_j\overline W_i\,dy
              +\|Y_{\rm ph}\|_{\mathcal P}^2
\]
its group bound is $e^{\|\mathcal B\||t|}$ for the bounded block $\mathcal B$ below.

**Proof.** Since $\gamma^{ij}n_j=n_i$, substitution of Lemma 1 into $\mathcal E=B(c)$ gives (F3). Treat $W$ as an extra independent variable and replace every spatial derivative of $H$ in the lower order terms by $W+16\pi n F$. In this larger $L^2$ product let $D_\alpha V=\nabla(\alpha V)$ with domain $H^1$ and target norm weighted by $\gamma^{ij}$. This operator is closed and densely defined, and $D_\alpha^*W=-\alpha\partial_i(\gamma^{ij}W_j)$ on its maximal distributional domain by testing on smooth functions and density. All operations commute with the angular projection, including the spatial index of $W$. The block
$(V,W)\mapsto(-D_\alpha^*W,D_\alpha V)$ is skew-adjoint by $D_\alpha^{**}=D_\alpha$. With zero principal action on $H,Y_{\rm ph}$ it generates a unitary group. The terms to add in order $(H,V,W,Y_{\rm ph})$ are
\[
 \mathcal B U=(\alpha V,\ \alpha(16\pi T_0-2\mathcal R),\
                    -16\pi n F(\mathcal G),\ \mathcal G).
\]
They are bounded by Lemma 1 and the coefficient bounds. The iterated Duhamel series for $t$ of either sign has terms bounded by $(|t|\|\mathcal B\|)^j/j!$, giving the estimate and the generator with unchanged domain.

The distribution $\partial_i H-W_i-16\pi n_i F$ has zero time derivative by these equations. This holds first on the enlarged domain, then on all enlarged data by continuity into $H^{-1}$. Its kernel is closed. On that kernel the two norms are equivalent by Lemma 1 and ellipticity. The restricted group generator is the part of the enlarged generator there, since difference quotients in a closed invariant subspace converge exactly when they converge in the ambient space. This proves the claimed domain including cancellation at the jump. $\square$

### Lemma 3. Weak Bianchi and geodesic conservation

For any energy history obeying (F1), with $H_t$ continuous into $L^2$, one has $\nabla^\mu\mathcal E_{\mu\nu}=0$ as a spacetime distribution, including at the matter edges.

**Proof.** Fix a compactly supported smooth spacetime vector $\psi^\nu$. Define the test density $B_\psi^{\mu\nu}(g)=\sqrt{-g}\,\nabla^{(\mu}\psi^{\nu)}$. The linearized integrated Bianchi identity is
\[
 \langle\delta G,B_\psi(g)\rangle+\langle G,\delta B_\psi[b]\rangle=0 .
\]
This follows by differentiating the smooth identity and then mollifying locally in spacetime to reach the given regularity. More explicitly, on the support of the test the approximating metrics converge in $C^1$ with second derivatives uniformly bounded and converging in $L^2$. The variations converge in $H^1$. Thus $B_\psi$ converges in $H^1$, $\delta B_\psi$ in $L^2$ and $G$ in $L^2$. In $\delta G$ the second derivatives of $b$ are taken in divergence form plus first derivatives with uniformly converging coefficients. The remaining bounded curvature coefficients times $b$ converge locally in $L^2$ by dominated convergence along an almost everywhere convergent subsequence. This gives convergence in $H^{-1}$ and proves the identity without differentiating a discontinuous curvature as a function.

For $T$ in place of $G$, the unvaried mass-shell integrand after this contraction is
\[
 (p_\mu p_\nu/p^t)\nabla^\mu\psi^\nu
       =\frac{d}{dt}\big(p_\nu\psi^\nu\big)
\]
along each geodesic. In taking its variation include $p_t=-\mathcal H$, the change in $\psi^\nu$ due to displacement, and the change in the test density. The differentiated left side integrated over labels and time is exactly the sum of the two stress pairings by (F2). The differentiated right side is the time derivative of the first variation of $p_\nu\psi^\nu$ since (F1) is the tangent equation. This calculation is valid for almost every label on compact time intervals. In current phase coordinates $Y_{\rm ph}$ has material derivative in particle $L^2$, and the evaluated metric and its first derivatives belong to spacetime particle $L^2$ by Lemma 1. Equivalently pull back along the measure-preserving rotations to make these time derivatives weak derivatives on each orbit, by approximation and Fubini. Background second derivatives occur at interior radii almost everywhere. The time integral is zero by compact support. Subtracting $8\pi$ times this identity cancels the two $\delta B_\psi$ terms by the background equation. In particular the derivative of the zero-extended moment in Lemma 1 was paired on the entire slice. Discarding the jump term would change the identity. $\square$

### Lemma 4. Propagation of both constraints

In $\mathcal X$, the conditions $c=0$ and $\mathcal E_{t\nu}=0$ at the initial slice define a closed subspace invariant under the group of Lemma 2.

**Proof.** By parity only $c_A$ can occur. On reduced solutions $c\in C_tL^2$, $c_t\in C_tH^{-1}$ where $c_t$ here means the time derivative. For the latter use (F3) in distributions, so that one spatial derivative of the flux is allowed. At each slice $\mathcal E_{tA}=B(c)_{tA}=\tfrac12\partial_t c_A$ since the background has no time-angular connection terms. The other normal components vanish by parity. Equivalently the normal constraint is the first variation of the ADM momentum equation with the shift and velocity taken from that slice. Thus the stated conditions give continuous linear zero conditions in $L^2\oplus H^{-1}$.

Taking the divergence of $B(c)$ in Lemma 3 gives $\Box_g c+\mathrm{Ric}\,c=0$. The commutator identity follows in distributions by approximation as in Lemma 3 or by integration against smooth tests, since the connection is Lipschitz and the Ricci coefficient is bounded. On angular covectors write this equation as $\partial_t^2 c+\mathscr L c=0$. In $L^2(\alpha^{-1}d\mathrm{vol}_\gamma)$ the spatial operator has form on $H^1$
\[
 a(z,z)=\int\alpha\left(|D^\gamma z|^2-\frac{d}{r^2}|z|^2\right)d\mathrm{vol}_\gamma .
\]
Indeed $\mathrm{Ric}_A{}^B=4\pi\rho\,\delta_A^B$ by the background equation, and the lapse drift combines with the spatial Laplacian into $\alpha^{-1}D_i^\gamma(\alpha D^i_\gamma z)$. The angular derivative costs at least $5|z|^2/r^2$ in sphere integral. The tangential part uses the rough Laplacian eigenvalue $6-1=5$ of the axial harmonic, obtained by commuting the sphere gradient of a degree-two scalar with its Laplacian and applying the parallel Hodge star. The normal part adds a square. Thus $a\ge(1-\|d\|_\infty/5)\int\alpha |D^\gamma z|^2$. The form plus the squared $L^2$ norm is equivalent to the $H^1$ norm.

The nonnegative self-adjoint operator of this form has domain the projected $H^2$. Here are details of the elliptic regularity used at the edge. For this step extend the form to spatial covectors using the same scalar potential and shift it by a large positive constant. The operator preserves the axial sector by rotation and parity. In Cartesian components the divergence coefficients are uniformly elliptic Lipschitz matrices, and the expanded lower order terms are bounded from $H^1$ into $L^2$. In the weak equation with $L^2$ right side move those terms to the right. Testing with $-\delta_{-h}\delta_h z$ for a spatial difference quotient gives
\[
 c_0\|\nabla\delta_h z\|_2^2
 \le C(\|f\|_2+\|z\|_{H^1})\|\nabla\delta_h z\|_2 .
\]
Here the coefficient difference quotient costs its Lipschitz bound and $\|\delta_{-h}\delta_h z\|_2\le\|\nabla\delta_h z\|_2$. Taking limits in each direction gives $H^2$. Conversely $H^2$ maps to $L^2$. Projecting back and using the coercive form proves the domain assertion and graph norm equivalence for $1+\mathscr L$.

Consequently $J_0=(1+\mathscr L)^{-1}$ maps $L^2$ into $H^2$, $H^{-1}$ into $H^1$ by the form and $H^{-2}$ into $L^2$ by duality. Smooth projected tests are dense in $H^2$, so the equation for $c$ holds by transposition in $H^{-2}$. The function $z=J_0c$ has $z,z_t,z_{tt}$ continuous into $H^2,H^1,L^2$, respectively, and solves $z_{tt}=-\mathscr L z$ since $J_0\mathscr L c=c-J_0 c$. Its two initial data vanish. Differentiating $\|z_t\|^2+a(z,z)$ proves $z_t=0$, hence $z=c=0$. This proof imposes no extra boundary datum on the gauge wave. $\square$

### Lemma 5. Hamiltonian closure

Let $\mathcal K\subset\mathcal P$ be the closure of projected $X_G|_{z_0}$ for smooth compactly supported scalar phase Hamiltonians $G$. Then
\[
 \mathcal X_{\rm phys}=\{U\in\mathcal X:\ c=0,\ \mathcal E_{t\nu}=0,\ Y_{\rm ph}\in\mathcal K\}
\]
is closed and invariant in both time directions. Its generator $\mathcal A$ is (F3) on $D(\mathcal A_0)\cap\mathcal X_{\rm phys}$.

**Proof.** For the homogeneous tangent equation use a smooth extension of the *matter-side* radial formulas across both endpoints, with a cutoff outside a larger neighborhood of the compact phase graph. Such an extension exists since $r'=k>0$ and the matter-side coefficients extend smoothly in $r$. Momentum dependence of $\mathcal H_0$ is smooth even at zero covector. For a finite time the extended flow $\Phi_t$ agrees along the graph and its differential agrees at almost every label, all interior orbits staying at their radius. The propagated generators give
\[
 D\Phi_t(X_G)\circ\Phi_{-t}=X_{G\circ\Phi_{-t}}
\]
by symplectic invariance. Smooth cutoffs may equal one near the graph. The projected sector is preserved since rotations and parity act canonically. This proves invariance of the closure by continuity. The forcing $X_{\delta\mathcal H}$ belongs to it by spatial $H^1$ approximation of $b$, smooth extension of background factors and the bounded evaluation in Lemma 1. Duhamel's formula in $\mathcal P$ preserves this closed subspace for either sign of time. Lemmas 2 and 4 now apply. $\square$

## 2. Analytic resolvent

### Lemma 6. The diagonal particle matrices

Let $M_{\rm free}$ be the multiplication matrix of (F1) with zero field. Form $M$ by retaining only the radial field derivative $\partial_x H=16\pi F$ in the forcing, setting the undifferentiated and angularly differentiated field to zero. Then $M_{\rm free}$ has purely imaginary spectrum at each radius, including possible zero. For $M$, the only possible eigenvalues with positive real part are the positive real roots
\[
 (s^2+b_1-1)(s^2+c_1-1)+4s^2=0,\qquad
 s=\lambda/\Omega,\quad a_1=1-6u+d/u,\quad
 b_1=a_1+2d,\quad c_1=a_1-dw/2 .                                    \tag{A11}
\]
Here $c_1$ is a local stiffness, independent of the time-window constant used for warm stars.

**Proof.** At $L>0$, angular momentum vector $n\times p^\sharp_{\rm ang}$ is conserved by the central Hamiltonian. Its three variations have rank three on the four-dimensional angular tangent space. In the frame $(n,l,b_0)$ the two transverse tilts and the change in length give three independent variations, and the kernel is the phase translation along $J$. The retained derivative acts only on $P$ and hence leaves the conservation law unchanged. For $\Re\lambda>0$, $\lambda+\Omega J$ is invertible on finite frame coefficients because the rotations are unitary. Each Cartesian component of the angular momentum variation therefore vanishes for such an eigenvector. The remaining phase obeys $(\lambda+\Omega J)\zeta=\mathcal H_{xL} X$ and is determined by $X$.

Set $\mathcal D=\lambda+\Omega J$. For the free block $\mathcal D X=A P$, $\mathcal D P=-\mathcal H_{xx}X$ and
\[
 A\mathcal H_{xx}=\alpha^2[d(1+2w)+w(1-6u)]/r^2=\Omega^2 a_1 .
\]
This follows by differentiating $\mathcal H_{0,x}=\mathcal H_0(k/r)(w-L^2/(r^2+L^2))$ at fixed $L,p_x=0$. As $a_1>0$, the free eigenvalue argument excludes both open half-planes, applying the same calculation with negative real part. For $M$ the additional radial force in $\mathcal D^2 X$ is
\[
 8\pi\alpha^2\rho\left\langle
 \left[(-1+w\cos\theta)^2-(1-w)^2/2\right]\widetilde X
 \right\rangle .
\]
Indeed $-\partial_x\delta\mathcal H$ supplies $\alpha e\,\partial_x b(K,K)/2$ for the retained term. Trace reversal of $16\pi F$ gives the bracket with $\theta$ the relative angle and $\widetilde X$ the other direction. The doubled kernel has cosine coefficients $-4w,w^2$ at frequencies one and two. The columns $D,E$ have just those frequencies, so the two contributions are $-2d\Omega^2 X_D$ and $dw\Omega^2 X_E/2$. Expanding $(s+J)^2$ gives diagonal entries $s^2+b_1-1,s^2+c_1-1$ and off-diagonal entries $-2s,2s$. This proves (A11). Both stiffnesses are positive since $u<1/6$ and $uw/2<1$. The quadratic in $s^2$ has positive linear coefficient $b_1+c_1+2$ and discriminant $(b_1-c_1)^2+8(b_1+c_1)>0$.

Uniformity near the inner edge follows in ambient components. The finite matrices extend continuously to both one-sided endpoints because the Hamiltonian is smooth there from the occupied side, the frame is independent of the size of the covector and the derivative feedback uses $F$ without division by $L$. At $r=1+$ the flow vanishes, $\mathcal H_{xx}=0$, $F=0$ and the tangent is a velocity shear (momenta constant), with only zero eigenvalues. $\square$

Define $\Lambda_c$ as the maximum positive local rate assigning zero when there is no positive root. The rate is continuous up to the endpoints. Near $1$ both $b_1-1,c_1-1$ are positive since $d/u=2/(r-1)$. At $5-$ both are negative by substitution. At $11/3$ they have opposite signs. Thus the union of positive rates is $(0,\Lambda_c]$. Write
\[
 \mathcal O=\{\Re\lambda>0\}\setminus(0,\Lambda_c] .
\]
This is connected. Lemma 6 and compactness of the closed radial interval give bounded analytic inverses of $\lambda-M$ on $\mathcal P$ locally on $\mathcal O$, and of $\lambda-M_{\rm free}$ throughout the open right half-plane. The latter preserves $\mathcal K$. For example, on a sufficiently large right half-plane this follows by the homogeneous group of Lemma 5, then by the identity theorem after projecting to $\mathcal P/\mathcal K$.

### Lemma 7. Removing the differentiated moment

For $\Re\lambda>0$ the operator
\[
 P_\lambda=\lambda^2\alpha^{-2}-\partial_i(\gamma^{ij}\partial_j)
\]
is an isomorphism $H^1\to H^{-1}$. Put $D_\lambda Y_{\rm ph}=-16\pi P_\lambda^{-1}\partial_i(n_iF)$. On a closed annulus with the shell in its interior, the maps into local $L^2$
\[
 D_\lambda,\qquad \nabla_{\mathrm{ang}}D_\lambda,\qquad
 \partial_x D_\lambda-16\pi F
\]
are compact, analytically dependent on $\lambda$. The last expression denotes the difference of the two operators on the particle variable.

**Proof.** Multiply the weak form of $P_\lambda$ by $\bar\lambda$. Its real part on a field equals $\Re\lambda$ times the sum of the gradient energy and $|\lambda|^2$ times the $\alpha^{-2}$-weighted squared norm. Lax–Milgram gives the inverse, locally analytic by a Neumann expansion. Projection commutes with the operator. Local Rellich compactness and finite harmonic degree give the first two claims. For a Cartesian component $U$ of $D_\lambda Y_{\rm ph}$ the radial equation on the annulus reads
\[
 \partial_x\{x^2(\partial_x U-16\pi F_{\rm comp})\}
       =x^2(\lambda^2\alpha^{-2}U-r^{-2}\Delta_{\mathbb S^2}U).
\]
Here the divergence uses Cartesian measure $dy$ and the tangential inverse metric factor $(x/r)^2$. The right side is bounded in $L^2$ because the angular expansion is finite. Thus the bracket is bounded in $H^1$ in the radial coordinate across both edges. Compactness follows by one-dimensional Rellich on each of finitely many coefficients. Analyticity in the $L^2$ targets follows by composition, with compact operators norm closed. $\square$

### Lemma 8. Fredholm continuation for the constrained problem

The resolvent of $\mathcal A$ continues meromorphically on $\mathcal O$ with finite-rank principal parts. Every point of $\mathcal O$ where the continued inverse is regular is a resolvent point. At poles $\lambda-\mathcal A$ is Fredholm of index zero and has nontrivial kernel.

**Proof.** First use arbitrary reduced data $(f_H,f_V,f_Y)\in\mathcal X$. Substitute $V=(\lambda H-f_H)/\alpha$ into the other rows of $\lambda-\mathcal A_0$. The wave row in $H^{-1}$ becomes
\[
 P_\lambda H+16\pi\partial_i(n_iF)+2\mathcal R(H;\lambda H-f_H)-16\pi T_0
 =f_V/\alpha+\lambda f_H/\alpha^2 .
\]
The second argument of $\mathcal R$ is the prescribed time derivative. Terms in $\mathcal R$ depending on $f_H$ may be moved to the right. All lower wave terms in $(H,Y_{\rm ph})$ are compact to $H^{-1}$. On bounded sets in space this is the compact embedding of supported $L^2$ into $H^{-1}$ by duality and Rellich, including a bounded coefficient times a first derivative. Outside large balls the operator norm tends to zero by coefficient decay. The particle row in $\mathcal P$ is $\lambda Y_{\rm ph}-\mathcal G(H,Y_{\rm ph})=f_Y$.

Make the bounded triangular change $Z=H-D_\lambda Y_{\rm ph}$. In the weak spaces $H^1\oplus\mathcal P\to H^{-1}\oplus\mathcal P$ the pencil becomes
\[
 \begin{pmatrix}P_\lambda&0\\-\mathcal G(\,\cdot\,,0)&\lambda-M\end{pmatrix}
       +K_\lambda ,
\]
where $K_\lambda$ is compact and analytic. For the particle row this is exactly Lemma 7 followed by bounded evaluation on the graph. The displayed triangular block has bounded analytic inverse on $\mathcal O$. Any solution with energy data has $V\in H^1$ and the combined flux divergence in $L^2$ by the wave row, hence belongs to the domain in Lemma 2. In particular for large positive $\lambda$ the homogeneous problem is injective by that lemma. The identity plus compact operator obtained by inverting the triangular block is then bijective by the compact Fredholm alternative.

For details of analytic continuation, locally approximate the compact term after inversion at a parameter by a fixed finite-rank operator $F_0$ within $1/3$ in norm. On a smaller neighborhood the analytic remainder has norm below $2/3$. Invert identity plus remainder by its Neumann series. Writing $F_0=UV$ through a finite-dimensional space leaves an operator $I+U_\lambda V$ with analytic $U_\lambda$. Where $\det(I+VU_\lambda)\ne0$ the inverse is $I-U_\lambda(I+VU_\lambda)^{-1}V$. This formula gives only finite-rank polar coefficients. The determinant cannot vanish identically in a neighborhood continued from an invertible one since the overlap contains an invertible point. Chains of overlapping disks from the large real point cover $\mathcal O$. Composing back yields the meromorphic reduced energy inverse.

On input in $\mathcal X_{\rm phys}$ its projection to $\mathcal X/\mathcal X_{\rm phys}$ vanishes on an open right half-plane by the Laplace representation of the invariant group, hence meromorphically everywhere. Restrict. At a removable point the relation $\mathcal A R_\lambda=\lambda R_\lambda-I$ passes to the limit by closedness. The left inverse relation on $D(\mathcal A)$ passes by continuity too. At an actual pole all Laurent coefficients take values in the domain by contour integration in graph norm. For constant Laurent coefficient $R_0$ and residue $\Pi$, the two inverse relations give
\[
 (\lambda_0-\mathcal A)R_0=I-\Pi,\qquad
 R_0(\lambda_0-\mathcal A)=I-\Pi|_{D(\mathcal A)} .
\]
In particular the kernel lies in a finite-dimensional space and the range contains a closed finite-codimensional subspace, so is closed of finite codimension. The index is zero by local constancy for the bounded pencil from the fixed graph domain and invertibility at nearby points. The leading nonzero polar coefficient maps into the kernel. $\square$

## 3. Identification with the scalar matching function

The equations (1)–(7) below fix the conventions used in the other notes. The [symbolic calculation](../cold/derive.py) includes the complete mixed and angular linearized Ricci calculation for arbitrary gauge amplitude, the canonical first jet, the projected stress and the matrix elimination. The following argument explains how those identities act on the energy domain.

### Lemma 9. Gauge-invariant rows

Fix one angular tensor and use $Z=Tn\times n$ as a vector on the unit sphere, so $D=Z\cdot l$. Write
\[
 b_{aA}=r^2 k_a Z_A,\quad b_{AB}=2r^2 H_o\mathring D_{(A}Z_{B)},\quad
 q_a=k_a-\partial_a H_o,\quad C=\frac{r^4}{\alpha}(q_t'-\lambda q_x)
\]
where $a=t,x$ and $\partial_t=\lambda$. For $\Re\lambda>0$ the two mixed equations in the representative $H_o=0$ are
\[
 C'=4r^2 q_t/\alpha+16\pi r^2\delta j,\qquad
 4\alpha r^2 q_x=\lambda C+16\pi\alpha r^2 Q .                         \tag{1}
\]
Here $\delta T_{aA}-p_T b_{aA}$ has coefficients $-\alpha\delta j,Q$. The particle response is unique in the energy class, with generator restriction $g$, ambient partial $\zeta=\partial_L g_{\rm amb}|_{z_0}$ and radial displacements $X,P$. Its interior equations are
\[
 \begin{aligned}
 \mathcal Dg&=-L q_t D,&
 \mathcal D\zeta&=-q_tD-\mathcal H_{LL}Jg+\mathcal H_{xL}X,\\
 \mathcal DX&=A(P-Lq_xD),&
 \mathcal DP&=-\mathcal H_{xx}X+\mathcal H_{xL}Jg+L q_t'D .
 \end{aligned}                                                         \tag{2}
\]
The following moment identities hold with the differentiated moment extended by zero,
\[
 16\pi r^2\delta j=-(8\pi NL X_D)'-8\pi N(2Jg+LJ\zeta)_D,\qquad
 Q=\frac{\rho L}{2e^2 A}(\lambda X_D-\Omega X_E).                       \tag{3}
\]
Thus $W=C+8\pi NL X_D$ (a scalar, distinct from $W_i$ in Lemma 2) satisfies
\[
 W'=4r^2 q_t/\alpha-8\pi N(2Jg+LJ\zeta)_D,\qquad
 q_x=\frac{\lambda W-8\pi NL\Omega X_E}{4\alpha r^2}.                  \tag{4}
\]
In particular $q_t,W$ transmit continuously, and $C$ may jump at $r=5$.

**Proof.** The infinitesimal pullback by $\xi Z$ adds $\partial_a\xi,\xi$ to $k_a,H_o$ and subtracts $X_{\xi L D}$ from the phase tangent by the cotangent lift. The Hamiltonian change is $-(\partial_t+\{\cdot,\mathcal H_0\})(\xi LD)$. Thus the lift is compatible with (F1). The corresponding mixed stress change is $p_T r^2(\partial_a\xi)Z_A$ by the background stress. The identity can also be proved directly by changing the test in (F2), since the canonical phase measure is pushed by the lift. The scalar $\xi$ is only needed in $H^1$ on compact annuli. Its lift is bounded into $\mathcal P$. To see the metric calculation at this regularity, $q_t\in H^1_{\rm loc}$ and $q_x\in L^2_{\rm loc}$ on annuli. The only possible derivative $q_x'$ in (F1) is multiplied by $\mathcal H_{0,p_x}=0$ on the graph. The mixed equations use a radial derivative of $q_t$ in the curl and a distributional derivative of the curl. Thus smooth gauge approximation converges in all these identities.

For the mixed field calculation use $y_0=\cos\theta_{\rm sphere}$ and the axial harmonic $Z_\phi=y_0(1-y_0^2)$. Its rotations span degree two. Inserting $Q^\ell_{\mu\nu}$ and $S_{\mu\nu}$ of §1, the coefficient of $\delta G_{aA}-8\pi p_T b_{aA}$ equals that of $S_{aA}-R_\phi{}^\phi b_{aA}$. The two coefficients multiplied by $2r^2$ are $-\alpha C'+4r^2q_t$ and $-\lambda C/\alpha+4r^2 q_x$. Raising the time index on the curl gives $r^4g^{tt}(\lambda q_x-q_t')=C/\alpha$. Its negative divergence is $-\lambda C/\alpha$. These contractions give (1). The symbolic calculation keeps $H_o$ arbitrary.

The ambient Hamiltonian variation in the zero-tensor representative is $-LD(q_t+\mathcal H_{0,p_x}q_x)$. Apply $\partial_{p_x},-\partial_x,\partial_L$ to scalar generator transport
\[
 (\lambda+\mathcal H_{0,p_x}\partial_x-\mathcal H_{0,x}\partial_{p_x}
               +\mathcal H_{0,L}J)g_{\rm amb}=\delta\mathcal H .
\]
On the graph $X=\partial_{p_x}g_{\rm amb}$, $P=-\partial_x g_{\rm amb}$, $\delta L=-Jg$. The resulting rows are (2), where
$\mathcal H_{xL}=-2k(1-w)\Omega/r$ and $L\mathcal H_{LL}=(1-w)\Omega$. One can justify this first jet without any ambient resolvent assumption. For smooth forcing integrate the pullback of $\delta\mathcal H$ by $\Phi_{-s}$ against $e^{-\lambda s}$ from zero to a finite upper limit. Restricted values and first derivatives have limits as that limit tends to infinity. Indeed free tangent propagation is polynomially bounded uniformly on the shell. Its pointwise matrices have bounded norm and imaginary spectrum by Lemma 6, so unitary triangularization and iteration of the strictly upper triangular part give a polynomial of degree at most the matrix size minus one. The value integral uses only rotations. The terminal term in scalar transport and its jet therefore tend to zero. The resulting Hamiltonian tangent equals $(\lambda-M_{\rm free})^{-1}X_{\delta\mathcal H}$ by the pushforward identity of Lemma 5. This proves uniqueness including any relabelling. Smooth forcing approximations in $q_t\in H^1,q_x\in L^2$ converge in this formula. The generator and phase columns in (2) also converge on interior intervals. There is no independent compatibility assumption on derivatives along the graph.

For the current, the ADM momentum test uses $p_A$ against the number measure divided by spatial volume. The odd volume variation is zero. Testing with $Z$ gives $LD$. Since $\langle lD\rangle=Z/2,\ \langle lE\rangle=0$, the displacement gives the first term of (3). For the angular term take the canonical bracket $\{LD,g_{\rm amb}\}$. At fixed $L$ the angular Liouville volume has factor $L\,dL$. Integration by parts with a radial momentum test $\chi(L)$ gives
\[
 \int \chi\{LD,g_{\rm amb}\}\,L\,dL\,d\omega\,d\theta
 =\int \chi' L^2 D\,Jg_{\rm amb}\,dL\,d\omega\,d\theta .
\]
Differentiate both powers of $L$, divide by $L$ and project using the same circle average. This gives $-(2Jg+LJ\zeta)_D/2$, also checked by the direct moving-frame bracket in the algebra record. Finally (F2) gives $\delta T_{xA}$ coefficient $\rho L P_D/(2e^2)$ since $p_x=0$. Subtract $p_T r^2 q_x=\rho L^2 q_x/(2e^2)$ and use (2). This proves (3). Adding the differentiated moment to (1) and inserting the shear equation gives (4). The right side of the derivative equation is locally in $L^2$ across both edges by the bounded stress remainder of Lemma 1. $\square$

### Lemma 10. Elimination and analytic columns

On $\mathcal O$, let
\[
 h=r q_t/\alpha,\quad j=W/r^2,\quad \tau=\lambda r/\alpha,\quad
 p=\tau^2,\quad g_*=p+w,\quad t_*=2k(1-w)w/g_*,
\]
\[
 B=d(1+4w)-6wu,\quad C_0=d(1+2w-w^2/2)-6wu,\quad
 \Delta=(p+B)(p+C_0)+4pw .
\]
Then the shell equations reduce to a first-order analytic matching problem. Writing $X/r=vY D+\tau Z_1 E$ on the open shell, one obtains
\[
 \begin{pmatrix}p+B&-2p\\ 2w&p+C_0\end{pmatrix}\binom Y{Z_1}
 =\binom{j+t_*h}{-wj/4+t_*h},                                          \tag{5}
\]
\[
 \begin{aligned}
 k\dot h &= k(1-w)h+(1+p/4)j-2dw(Y+pZ_1/4),\\
 k\dot j &=-2kj+(4+R)h+2dt_*(wY-pZ_1),\qquad
 R=2dw[3/g_*+(1-w)(p-w)/g_*^2].
 \end{aligned}                                                          \tag{6}
\]
Here a dot means $r\,d/dr$. After elimination the matrix for $k(\dot h,\dot j)^T$ acting on $(h,j)^T$ is
\[
 \begin{pmatrix}k(1-w)+U&T_1\\V_1&-2k-U\end{pmatrix},\qquad
 \begin{aligned}
 T_1&=1+p/4-\frac{2dw}{\Delta}[C_0+p(1-w)-pw(p+B)/16],\\
 V_1&=4+R+\frac{2dt_*^2}{\Delta}[w C_0+5pw-p(p+B)],\\
 U&=-\frac{2dw t_*}{\Delta}[3p+C_0+p(p+B-2w)/4].
 \end{aligned}                                                          \tag{7}
\]
In either vacuum $U=0,T_1=1+p/4,V_1=4$.

**Proof.** Solve $g=-L q_t\mathcal D^{-1} D$ with $\mathcal D^{-1}=(r/\alpha)(\tau-vJ)/g_*$. Eliminate $P=\mathcal DX/A+Lq_xD$ from (2) to get
\[
 (\mathcal D^2+A\mathcal H_{xx})X
 =A L[(\alpha C/r^4)D-\Omega q_x E]+A\mathcal H_{xL}Jg .
\]
Insert $C=W-2drvX_D$ and (4), then scale the two rows by $r/(\alpha^2 v)$ and $r/(\alpha^2\tau)$ respectively. This gives (5). Differentiate $h,j$ using $k\dot f=rf'$, $q_t'=\alpha C/r^4+\lambda q_x$ and (4). In the second row insert $\zeta=\mathcal D^{-1}(-q_tD-\mathcal H_{LL}Jg+\mathcal H_{xL}X)$ to obtain (6). Inserting the adjugate of (5) divided by $\Delta$ in (6) gives (7). The [exact residual checks](../cold/derive.py) include all entries. Lemma 6 gives $\Delta\ne0$, since it equals $w^2$ times (A11) on the open shell and $p^2$ at $r=1+$. Also $g_*\ne0$. All shell coefficients thus extend one-sidedly, bounded on compact subsets of $\mathcal O$ uniformly over radius. The usual integral iteration, with $n$-th term bounded by the $n$-th power of the integrated coefficient norm divided by $n!$, gives analytic transfer. $\square$

### Lemma 11. Equality of matching zeros and energy eigenvalues

Propagate the regular core column to $r=5$ using (7), with continuous $h,j$. Take its determinant with the decaying exterior column at 5. This analytic determinant has a zero at $\lambda\in\mathcal O$ if and only if $\mathcal A$ has that eigenvalue.

**Proof.** In the core $4h=\dot j+2j$ and $\ddot j+\dot j=(6+p)j$. The regular column has $j=r^2\sum_{n\ge0}a_n r^{2n}$, $a_0=1$, $a_n/a_{n-1}=(\lambda/\alpha(1))^2/[2n(2n+5)]$. The second exponent is $-3$. The latter violates energy since $j=C/r^2=(r^2/\alpha)(k_t'-\lambda k_x)$ and the physical mixed components are $r k_t,r k_x$. Their first spatial derivatives are locally square integrable in the energy gauge, so $j\in L^2(r^2dx)$ at the center.

In the exterior $f=k^2=\alpha^2$, $dz/dr=1/f$ and $\Psi=rj$. Eliminating $4h=k(\dot j+2j)$ gives
\[
 \Psi_{zz}=(\lambda^2+V_e)\Psi,\qquad V_e=f(6/r^2-6m/r^3).
\]
Choose $z(5)=0$ and $U=e^{\lambda z}\Psi$ by
\[
 U(z)=1+\int_z^\infty
        \frac{1-e^{-2\lambda(y-z)}}{2\lambda}V_e(y)U(y)\,dy .
\]
The kernel before $V_e$ has modulus at most $1/|\lambda|$. Since $V_e$ is integrable, ordered integrals give convergence locally uniformly in $\mathcal O$ by the exponential series, also for the first spatial derivative using the differentiated kernel. Thus $U\to1,U_z\to0$ at infinity. Reduction of order using $\Psi(z)\int^z\Psi(s)^{-2}ds$ on a sufficiently large tail gives a second solution asymptotic to $e^{\lambda z}/(2\lambda)$. This follows by dominated convergence after shifting the integration variable by $z$ and using $\Re\lambda>0$. It violates $j/r\in L^2(r^2dx)$, necessary from the same mixed components. Both selected columns are nonzero and analytic.

For an eigenvector Lemmas 4 and 9 imply the mixed equations and (7). If both invariant fields vanish, the unique forced particle response in the zero-tensor representative vanishes. The metric is a pure gauge $\mathcal L_\xi g$, with $\xi$ an angular vector. Since $\lambda\ne0$, the $tA$ component gives $\xi_A=b_{tA}/\lambda$ globally in $H^1$. The harmonic gauge equation is $(\lambda^2+\mathscr L)\xi=0$ by the gauge divergence identity $\nabla^\mu(\mathcal L_\xi g-\tfrac12g\,\mathrm{tr}\mathcal L_\xi g)_{\mu\nu}=(\Box+\mathrm{Ric})\xi_\nu$. Testing after multiplication by $\bar\lambda$ and using Lemma 4 forces $\xi=0$. Hence a nonzero eigenvector requires a matched column.

Conversely, a zero supplies a nonzero pair on the whole line of radii. Recover $X,q_x,C$ by (5) and (4), and use $H_o=0$. The metric has finite energy off the interfaces by the two asymptotics. At the center its mixed orthonormal coefficients are $O(r^2)$ and $O(r^3)$ with derivatives $O(r)$ and $O(r^2)$. These give no point source by integration over shrinking spheres. On the shell the forcing from $q_t,q_x$ is bounded in $\mathcal P$, so the free particle inverse gives a unique tangent in $\mathcal K$ by Lemma 9. Its $X$ is precisely the one used in reconstruction because (5) and (6) were obtained by reversible substitutions in (2) and the free homogeneous tangent has no such eigenvalue. The curl and (4) hold distributionally since $q_t,W$ are continuous. Therefore the mixed equations include the exact current jump.

Remove the possible jump of $q_x$ at each edge by adding a gauge $\xi Z$ where locally $\xi'=-q_x$, using an integral from the edge and a cutoff supported in a slightly larger annulus. This $\xi$ is continuous piecewise $H^2$. The new $k_x,k_t,H_o$ are continuous piecewise $H^1$, hence the metric is in global $H^1$. Add the associated particle change from Lemma 9. It lies in $\mathcal K$ by smooth approximation. The mixed equations still hold by the same lemma. Lemma 3 now implies the angular equation, since only the axial angular tensor can remain and $\mathring D^B\mathring D_{(B}Z_{A)}=-2Z_A$ has no kernel in this multiplet.

Finally, for gauge divergence $c$ of this representative solve $(\lambda^2+\mathscr L)\xi=\alpha^2 c$ using the form in Lemma 4. Rotation of the form by $\bar\lambda$ gives coercivity on $H^1$, and $c\in L^2$ gives $\xi\in H^2$ by the same elliptic estimate. Adding its Lie derivative and the cotangent particle lift imposes harmonic gauge. The lift is in the Hamiltonian closure, and the variation of the Einstein equation under this change is zero as a distribution by covariance of the background equation, or by the mixed equations and conservation just used. The result has $V=\lambda H/\alpha\in H^1$ and combined flux divergence in $L^2$ by (F3). Thus it is an eigenvector in the stated generator domain. $\square$

The angular multiplet repeats the same scalar test. No equality of orders of scalar zeros and full operator algebraic multiplicities is used. Analytic rescaling of the columns by nowhere-zero factors, or moving the determinant to the other edge, preserves the zeros by the determinant formula for a fundamental matrix.

## 4. Why the excluded interval is essential

### Lemma 12. Weakly null sequence on the constrained domain

For every $0<\lambda\le\Lambda_c$ the range of $\lambda-\mathcal A$ fails to be closed or its kernel has infinite dimension. In particular these and only these points are in the Fredholm essential spectrum in the open right half-plane.

**Proof.** Choose an interior radius giving this rate. On a fixed compact interior annulus about it let $\varphi_\eta$ be a smooth bump of $L^2(dx)$ norm one supported within proper distance $\eta$ of the radius, so $\|\varphi_\eta\|_1\le\sqrt{2\eta}$. Freeze starred coefficients there and set
\[
 X=\varphi_\eta[2sD+(s^2+b_1-1)E],\quad
 P_0=A_*^{-1}(\lambda+\Omega_*J)X,\quad
 \zeta=(\lambda+\Omega_*J)^{-1}\mathcal H_{xL,*}X .
\]
Here $s,b_1$ are frozen too. Together with a phase change $\zeta X_L$ these give a leading tangent $Y_0$ solving the frozen diagonal equation of Lemma 6, with error $O(\eta)$ for the varying multiplication matrix. Enforce the Hamiltonian condition using the generator
\[
 G=\beta\int_{x_{\rm left}}^x(L'\zeta-P_0)\,dy+p_x X
                     +(L_{\rm amb}-L(x))\zeta
\]
with $\beta=1$ near the support and compactly supported on a larger annulus. Use smooth phase cutoffs equal to one near its graph, where $L$ is separated from zero. The first term and its angular derivatives are $O(\sqrt\eta)$ uniformly. The tangent $Y=X_G$ has exactly the stated $X$, and its difference from $Y_0$ in $\mathcal P$ is $O(\sqrt\eta)$ by differentiation of the generator. The moment $F$ is unchanged.

With time factor $e^{\lambda t}$ the reduced field equation on the annulus in radial coefficients is
\[
 H''-16\pi F'+B_1H'+B_0H+B_2Y=0
\]
for bounded smooth matrices obtained by collecting terms in (F3). All angular differentiation and moments are finite matrices there. Let $I_i$ denote a primitive from the left multiplied by a smooth cutoff equal to one on the support of the integrand, using successively larger annuli. Then $\|I_i f\|_\infty+\|(I_i f)'-f\|_{H^1}\le C\|f\|_1$, since the derivative of the cutoff multiplies a constant primitive. Define
\[
 W_{\rm corr}=-I_1(B_1\,16\pi F+B_2Y),\qquad H=I_2(16\pi F+W_{\rm corr}).
\]
Here and in the following estimates there is a fixed finite number of cutoffs on the chosen annulus. Since $F,Y$ have $L^1$ norm $O(\sqrt\eta)$ in angular coefficients, $H=O_{L^2}(\sqrt\eta)$, $H'-16\pi F=O_{L^2}(\sqrt\eta)$. Differentiation gives a wave residual of that size as well because $W_{\rm corr}'$ cancels both order-one lower terms. For the trial state $(H,\lambda H/\alpha,Y)$ the particle residual has the same bound by Lemma 6. Thus its exponential trial history has reduced energy residual $O(\sqrt\eta)$ on $0\le t\le1$.

It remains to put the initial state in the constrained space. In the static slicing let $K^s_{ij}=(D_i^\gamma b_{tj}+D_j^\gamma b_{ti}-\partial_t b_{ij})/(2\alpha)$, with trace zero by parity. The sole Einstein constraint is
\[
 (r^2K^s_{xA})'+\mathring D^B K^s_{BA}=8\pi r^2\delta j_A .
\]
This follows by taking the spatial divergence, in which the two mixed connection terms cancel by symmetry. Write $\delta j_A=-r^{-2}(r^2 j_A^X)'+j_A^{\rm lo}$, with $j_A^X=-F_{tA}/\alpha$ by the ADM number test. The low term has $L^1$ norm $O(\sqrt\eta)$ as it uses bounded moments and angular derivatives of $Y$. Initially $K^s_{AB}=O_{L^2}(\sqrt\eta)$ and $K^s_{xA}=-8\pi j_A^X+O_{L^2}(\sqrt\eta)$. Add to $K^s_{BA}$ a fixed unit-integral radial bump times the angular divergence inverse $Z_A\mapsto-\mathring D_{(B}Z_{A)}/2$ applied to the integral of $8\pi r^2 j_A^{\rm lo}-\mathring D^B K^s_{BA}$. For this corrected $K^s_{BA}$ the integrand now has zero integral. Set
\[
 K^s_{xA}=-8\pi j_A^X+r^{-2}\int_{x_{\rm left}}^x
        (8\pi r^2 j_A^{\rm lo}-\mathring D^B K^s_{BA})\,dy .
\]
Both changes are compact and $O_{L^2}(\sqrt\eta)$. Recover the spatial metric velocities, keeping the initial metric and particle state fixed. Set $c_A=0$ by solving for $\partial_t b_{tA}$ with coefficient $-\alpha^{-2}$. Its radial derivative term is $\partial_x b_{xA}=O_{L^2}(\sqrt\eta)$ since $F_{xA}=0$, so this costs $O_{L^2}(\sqrt\eta)$ too.

Write the resulting constrained data as $U_\eta$. Their norms are bounded above and separated from zero since $X$ has nonzero norm and density is positive on the annulus. They converge weakly to zero by concentration of $Y_0,F$ and strong convergence of the errors. Lemma 2 applied to the uncorrected exponential trial residual and the small initial correction yields
\[
 \sup_{0\le t\le1}\|S(t)U_\eta-e^{\lambda t}U_\eta\|_*=O(\sqrt\eta)
\]
for the constrained group. This estimate charges no derivative of the correction. The averages $Z_\eta=\int_0^1e^{-\lambda t}S(t)U_\eta\,dt$ obey $Z_\eta-U_\eta\to0$, and taking the difference quotient by shifting the integral gives $Z_\eta\in D(\mathcal A)$ and $(\mathcal A-\lambda)Z_\eta=e^{-\lambda}S(1)U_\eta-U_\eta\to0$. Closed range and finite kernel would bound the distance to the kernel by the residual, by the inverse theorem on its orthogonal complement in the domain with graph norm. The projection of $Z_\eta$ onto a finite kernel tends to zero, contradicting the lower bound. Lemma 8 excludes any other positive-real-part Fredholm obstruction. $\square$

The outside point spectrum still depends on the matching determinant. This argument gives neither a count of all its zeros nor a spectral mapping converse, a growth bound for the full semigroup, a nonlinear conclusion, or a statement for arbitrary warm distributions.
