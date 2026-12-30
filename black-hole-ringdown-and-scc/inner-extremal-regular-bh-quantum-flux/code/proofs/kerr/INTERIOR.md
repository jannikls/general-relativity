# The interior estimates without axial projection

Background for the matched Kerr input on a common open slab. Statements about the simple Kerr inner end apply only to the reference Kerr spacetime.

We work on any fixed Kerr block with $M=1$, $0<a<1$, for a real massless scalar. This part takes as input an **ordered** positive two-point distribution $G^+$ on the open interior, invariant under stationary and axial translations, with the scalar commutator, the bisolution property and the Hadamard wavefront condition there. See ADVANCED for these inputs. The argument below concerns what follows from these properties. It requires no extension of the quantum state across the inner horizon. Write $G^s=\Re G^+$.

We treat the full rotating equation. The rotation commutators, unequal radii, uniform derivative estimates and the traced contraction matter off the axis.

## 1. Statement

Use $A=r^2+a^2$, $A_-=2r_-$, $\Delta=(r-r_-)(r-r_+)$, $\Sigma=r^2+a^2\cos^2\theta$, $d=\sqrt{1-a^2}$, $r_\pm=1\pm d$, $\kappa=d/A_->0$, $\Omega=a/A_-$. Set
\[
 \tau=r_*,\quad dr_*/dr=A/\Delta,\quad u=t-\tau,\quad v=t+\tau,\quad
 y=(\theta,\psi),\qquad \psi=\phi-\Omega t .
\]
Every time derivative below fixes $y$. Write $X=\partial_t$, $Z=\partial_\psi$, $D_v=(X+\partial_\tau)/2$ and use a prime on a slot to indicate the second argument. Choose the real, symmetric local Hadamard subtraction $H$ of §2. Define
\[
 F=G^s-H,\quad K=D_v D_{v'}F,\quad W=[F],\quad
 \epsilon=r-r_->0,\quad w=e^{-2\kappa\tau}.
\]
Brackets mean restriction to the diagonal **at finite radius**. We prove that a smooth function $K_\infty$ exists with
\[
 K\big|_{\tau=T+s,\ \tau'=T+s'} =
 K_\infty(t+s-t'-s',y,y')+
 O_{C^j}\!\left((1+T)^3e^{-2\kappa T}\right)                        \tag{1}
\]
for each fixed $j$, uniformly for bounded offsets $s,s'$, all $t,t'$ and both spheres. Here $H$ is extended by the specified cutoff for large separations. Locally the statements hold for the germ of the subtraction, in smooth angular charts even at the poles. In particular there are uniform rapidly decreasing **localized** Fourier bounds in separation variables and the iterated diagonal estimate of MATCHING. Further,
\[
  \epsilon^2\Box W=O\big(\epsilon(1+|\log\epsilon|)^3\big).          \tag{2}
\]
The proof of these bounds uses no summation of a bare coincidence series. Identification of $K_\infty$ by its distributional limit is separate. Equations (1)–(2) hold whether or not that identification has been made.

## 2. A smooth difference with controlled wave defects

Define
\[
 b=-\Delta/A^2,\quad B=1+b a^2\sin^2\theta,\quad
 \gamma=2ar/(A^2B),\quad c_A=(\log A)_\tau=-2rb.
\]
Completing the square in the Kerr metric gives
\[
 g=\Sigma b(-d\tau^2+B^{-1}dt^2)+\Sigma\,d\theta^2+
 \frac{A^2B}{\Sigma}\sin^2\theta\,[d\psi+(\Omega-\gamma)dt]^2 .
\]
The positive inner coordinates $U=e^{\kappa u},V=e^{-\kappa v}$ obey $UV=w$. Integrating the simple pole in $dr_*/dr$ gives $w=\epsilon$ times a smooth positive unit. Thus $b/w$ extends smoothly and positively, $b_\tau/b=\Delta_r/A+4rb\to-2\kappa$ and $\Omega-\gamma=O(w)$ smoothly. In $U,V$ the metric extends across both faces, by $w\,dt=(VdU-UdV)/(2\kappa)$ and $w(dt^2-d\tau^2)=-dU\,dV/\kappa^2$. At the bifurcation sphere it is
\[
 -c(y)\,dU\,dV+h_y,\qquad
 c=(\Sigma b/w)_{w=0}/\kappa^2>0,\qquad
 h=\Sigma_-d\theta^2+\frac{A_-^2}{\Sigma_-}\sin^2\theta\,d\psi^2 .
\]
In particular $d{\rm vol}_h=A_-d\Omega_{S^2}$. The polar expressions are smooth by using the round dual $\sin^2\theta\,d\psi$ of the rotation field and the divisibility of $A^2B/\Sigma-\Sigma$ by $\sin^2\theta$.

The future direction within the open block has increasing $\tau$. For causal curves the squares give $|dt/d\tau|\le\sqrt B\le 1+Cw$ and $|dy/d\tau|_{S^2}\le C\sqrt w$. Starting at point $P$, both $U$ and $V$ along the curve are at most their respective initial values times $\exp(C_1 w(P))$, by integrating the logarithmic derivatives. The angular excursion is at most $C_1\sqrt{w(P)}$. Thus for causal pairs both $UV',U'V$ are at most $w(P)\exp(C_1w(P))$ with $P$ the earlier point.

Use a smooth cutoff $\chi$ equal to one on $[0,1]$ and zero on $[4,\infty)$. In the late region $\tau,\tau'\ge\tau_0$ take
\[
 C_\rho=\chi(|y-y'|_{\mathbb R^3}^2/\rho^2)
         \chi(UV'/\rho^2)\chi(U'V/\rho^2),\qquad
 H=C_\rho H_0,
\]
where $\rho$ is fixed small, $e^{-\kappa\tau_0}\ll\rho$, and
\[
 H_0=\frac1{8\pi^2}\Re\left(\frac{\mathcal U}{\sigma_+}
    +\mathcal V\log(\sigma_+/\ell_0^2)\right).
\]
Here $\sigma$ is signed half squared distance with the Wightman prescription, $\mathcal U(P,P)=1$. Use an invariant smooth asymptotic sum of the transport series for $\mathcal V$, with the same cutoffs depending on $\sigma$ in a finite regular atlas. This is obtained by multiplying the $j$th term $\mathcal V_j\sigma^j$ by a cutoff equal to one near zero and supported so close to zero that the term is bounded by $2^{-j}$ in norms through order $\lfloor j/2\rfloor$ on the compact atlas pairs, for $j\ge 1$. The sum has the required jets on $\sigma=0$.

We record why this prescription works even on pairs with large relative Killing translation.

* On the closed cutoff support the four products of one $U$-coordinate and one $V$-coordinate are at most $4\rho^2$. A **single** boost $(U,V)\mapsto(e^\eta U,e^{-\eta}V)$ applied to both points makes $\max(U,U')=\max(V,V')\le2\rho$ in the new coordinates. These boosts are isometries, realized in the interior by time translation and axial rotation. Small $\rho$ puts both points in one of finitely many regular convex neighborhoods with margin. Use the short geodesic obtained by inverting the exponential map near its zero section, uniformly by compactness. The boosted formulas agree on overlaps. In detail the admissible boosts putting all four coordinates below $3\rho$ form an interval. Nearby boosts carry the short segment and transport solutions to the unique short ones in a larger convex chart. Subdividing the interval proves invariance. Freeze one admissible boost locally for differentiation.
* The local Hadamard expansion and smoothness of both wave residuals follow by comparison with a Hadamard state on a small globally hyperbolic extension neighborhood. See [Gérard–Wrochna §8.2](https://arxiv.org/pdf/1209.2604#page=31) for existence and [Khavkine–Moretti, Def. 15 and Thm. 9](https://arxiv.org/pdf/1412.5945#page=48) for the local expansion and microlocal characterization. In particular $\Box_i H_0$ is smooth in **both** variables since this comparison state is a bisolution. To justify the comparison on pairs, take a smaller causally convex diamond about the sphere point. Its intersection with $U,V>0$ is causally convex in the extension neighborhood. On either zero face the corresponding coordinate has nonpositive speed along future causal vectors. Upon normalization by a smooth temporal parameter the maximal speed is locally Lipschitz, as the maximum of smooth functions over a fixed compact velocity ball in a smooth frame. Grönwall excludes crossing back into the quadrant. For curves in the physical block with both ends in the small diamond, the preceding confinement bounds keep them inside the larger chart, so the diamond's causal convexity applies there too. Hence the two commutators restrict equally by finite propagation and uniqueness. The difference of ordered states is symmetric and satisfies both opposite wavefront cone inclusions, and so is smooth. A finite cover allows the boosted pairs above to fit inside these smaller diamonds.
* All causal pairs lie in the plateau, by increasing $\tau_0$. In a cutoff transition within the closed support there is a uniform positive lower bound for $\sigma$. Indeed in the balanced chart
\[
 2\sigma=h_y(\delta y,\delta y)+c(y)(UV'+U'V-w-w')+O(\rho^3).
\]
The chart difference $\delta y$ has size comparable to chord distance. At least one positive term is bounded below by a fixed positive multiple of $\rho^2$, and the negative terms and remainder are smaller by the choices of $\rho,\tau_0$. Outside the support, the spacelike pair has a smooth ordered covariance by locality and the opposite wavefront inclusions.

Thus $F$ is smooth, with choices having slack at $\tau_0$. Write $P=(\Delta\Sigma/A^2)\Box_g=-b\Sigma\Box_g$. Let $D$ indicate any word in $\partial_\tau,X$ and the three round rotations, in either slot. For every $j$,
\[
 |D^{\le j}P_i F|\le C_j w_i,\qquad i=1,2.                          \tag{3}
\]
Indeed $P_i F=b_i\Sigma_i\Box_i(C_\rho H_0)$. After extracting $w_i$ the remaining product is smooth on compact regular pairs by the wave residual assertion and the transition estimate. In those charts $X=\kappa(U\partial_U-V\partial_V)$ and $\partial_\tau=-\kappa(U\partial_U+V\partial_V)$ have bounded smooth coefficients, as do the rotations. This also handles derivatives in the *other* slot. Differentiating $w_i$ costs at most fixed constants times $w_i$. No derivative is taken of a maximum defining the boost.

## 3. Initial data on the whole noncompact slice

For every fixed order the derivatives of $F$ are bounded on a sufficiently thin slab about $\tau=\tau'=\tau_0$, uniformly in both $t,t'$ and both angles. With $|t-t'|$ bounded, stationarity and compactness give this assertion. For large $|t-t'|$, $C_\rho$ vanishes because one cross product is $e^{\kappa(|t-t'|-\tau-\tau')}$. Independent translates in $t$ of sufficiently small spacetime boxes about the two points are then spacelike separated, by the speed bound.

For completeness take real cutoffs equal to one on smaller boxes and write the oscillatory tests as $f_\xi,g_\zeta$ in their translated coordinates. Positivity gives
\[
 |G^+(\overline{f_\xi},g_\zeta)|^2
 \le G^+(\overline{f_\xi},f_\xi)G^+(\overline{g_\zeta},g_\zeta).
\]
Each diagonal factor is independent of its own translation, is polynomially bounded by finite order, and decays rapidly outside a slightly enlarged allowed null cone by the Hadamard wavefront condition on the compact box. This last assertion is the Fourier estimate for the localized kernel at paired frequencies $(\xi,-\xi)$ in one consistent orientation. Choose boxes small enough that the enlarged cone is disjoint from its negative. Locality makes the left side unchanged for the transposed positive covariance, whose diagonal estimates have opposite cones. Select the ordering giving rapid decay in the larger frequency, with fixed angular margin from its allowed cone. Its arbitrarily high decay absorbs the polynomial in the smaller frequency. Thus the localized transform is $O_N((1+|\xi|+|\zeta|)^{-N})$ uniformly in these independent translates. Fourier inversion in eight dimensions proves the claimed initial bounds. Finitely many boxes suffice modulo translations. This step uses positivity **before** subtraction. Smoothness at each finite pair by itself would be inadequate.

## 4. A coercive energy with all azimuthal modes

Put $D_0=X-\Omega Z$, $\alpha=a/A-\Omega$. From the scalar wave operator in [§1](DERIVATION.md),
\[
 P=\partial_\tau^2+c_A\partial_\tau-\mathcal L_\tau,\qquad
 \mathcal L_\tau=(X+\alpha Z)^2+
 b\big(\Delta_{S^2}+2a ZD_0+a^2\sin^2\theta\,D_0^2\big).
                                                                    \tag{4}
\]
Here $\Delta_{S^2}$ has nonpositive spectrum. The spatial quadratic form is
\[
 Q[q]=|(X+\alpha Z)q|^2+
 b\left(|q_\theta|^2+
        |(\csc\theta\, Z+a\sin\theta\,D_0)q|^2\right).
\]
It represents $-\mathcal L_\tau$ by spatial integration by parts with $dt\,d\Omega_{S^2}$, up to endpoint flux. The coefficients of the mixed terms are independent of $t,\psi$ and the form extends smoothly across both poles. With $s_\theta=\sin\theta$, the two non-meridional squares come from the matrix
\[
 \begin{pmatrix}
 1 & \alpha s_\theta/\sqrt b\\
 a\sqrt b\,s_\theta & 1-a\Omega s_\theta^2
 \end{pmatrix}
 \binom{Xq}{\sqrt b\, Zq/s_\theta}.
\]
Its determinant is $1-a^2s_\theta^2/A=\Sigma/A$, uniformly positive. Since $\alpha=O(b)$ all entries and those of the inverse stay bounded late. Consequently
\[
 c_0(|Xq|^2+b|\nabla q|^2)\le Q[q]\le C_0(|Xq|^2+b|\nabla q|^2),
 \qquad (\partial_\tau Q)[q]\le C\sqrt b\,Q[q].                     \tag{5}
\]
The last derivative acts only on coefficients. The $b_\tau$ contribution is nonpositive, and $r_\tau=\Delta/A=-bA$ gives $\alpha_\tau=-2ar(\Delta/A)/A^2=2ar b/A$. Since $A\ge A_->0$, this makes the remaining cross term at most $C\sqrt b\,Q$. This avoids the nonintegrable absolute logarithmic derivative of $b$. The coefficient of $|Xq|^2$ in $Q$ is $B$.

A related estimate is useful for packet convergence. For a normalized spheroidal wave $e^{-ipt}Y_{\ell m}(y;a\omega)$ with $p=\omega-m\Omega$, integration of $Q$ over the sphere yields
\[
 V=(\omega-am/A)^2+b(E-2am\omega),\qquad
 c_0 p^2\le V,\quad V_\tau\le C\sqrt b\,V,
 \quad V(\tau_0)\le C(1+\omega^2+E).
\]
Indeed $D_0$ acts by $-i\omega$, and the angular form integrates to the separation constant. For a radial row $R$ (here primes denote $\tau$ derivatives) satisfying $R''+c_AR'+VR=0$ and any fixed positive semidefinite Hermitian weight $M$, define $|R|_M^2=RMR^*$. Its energy $|R'|_M^2+V|R|_M^2$ has derivative at most $(2|c_A|+C\sqrt b)$ times itself. Thus $|(R'-ipR)/2|_M^2$ is bounded by a fixed constant times the initial energy, uniformly in labels and late radius. There is no division by $p$. This applies to the actual positive matrix, including any positive scalar factor in its measure, away from isolated threshold labels. Integrated control of the initial energies is a separate input.

## 5. Polynomial growth for the full remainder

Fix a final $T$, center $t_c$, and intervals $J_\tau$ centered there with radius $1+v_*(T-\tau)$, $v_*\ge\sup\sqrt B$. For $Pz=f$ put
\[
 E[q]=\int_{J_\tau\times S^2}(|q_\tau|^2+Q[q])\,dt\,d\Omega_{S^2}.
\]
In divergence form the endpoint term is bounded by
$2|q_\tau|\sqrt B\sqrt{Q[q]}\le\sqrt B(|q_\tau|^2+Q[q])$
by Cauchy–Schwarz for the positive spatial form against the covector $dt$. The moving endpoints pay this in full. Integration by parts and (5) give
\[
 E[q]'\le (2|c_A|+C\sqrt b)E[q]+2\|Pq\|_2\sqrt{E[q]} .
\]
Sum the energies over $q=X^p O^j z$ for all ordered words $O^j$ in round rotations with $p+j\le N$. Denote the square root of the sum by $\mathcal E_N$. Rotations commute with the round Laplacian and $X$. All other spatial terms of $\mathcal L_\tau-X^2$ are words of order two in $X,Z$ with coefficients of size $O(b)$ in every angular norm. The bracket of rotations is a rotation. Consequently the commutators in $Pq$ are sums of spatial words of order $1$ to $N+1$ on $z$, with $O_N(b)$ coefficients. For a word with an outermost rotation use the angular gradient energy of the remaining word and for one with outermost $X$ use its $X$-energy. By (5) their combined $L^2$ cost is at most $C_N\sqrt b\,\mathcal E_N$. Hence
\[
 \mathcal E_N'\le (|c_A|+C_N\sqrt b)\mathcal E_N+
  \left(\sum_{p+j\le N}\|X^p O^j f\|_2^2\right)^{1/2},
\]
with a regularized square root at zero. Both growth coefficients are integrable.

Suppose initial spatial derivatives of $z,z_\tau$ through $N+1,N$ respectively are bounded by $K_0$, and $|D^{\le N}f|\le K_0 w$ in this slot. Put $L_T=1+T-\tau_0$. The initial root energy is at most $C_N K_0\sqrt{L_T}$, and the source term is at most $C_N K_0 w\sqrt{L_T}$. Grönwall gives $\sup\mathcal E_N\le C_N K_0\sqrt{L_T}$. On the fixed interval $J_T$, integrate $q_\tau$ from the initial data to bound $\|q(T)\|_2\le C_N K_0 L_T^{3/2}$. This recovers the field without dividing by the degenerating angular weight. For higher time derivatives use $z_{\tau\tau}=f-c_A z_\tau+\mathcal L_\tau z$. Substitution reduces the number of $\tau$ derivatives and never increases total order. All coefficient derivatives are bounded, and $\Delta_{S^2}$ is a sum of squares of rotations. Thus derivatives of total order through $N$ have this same $L^2$ bound. With $N=j+2$, spatial $H^2$ embedding on the fixed three-dimensional box gives a pointwise bound through order $j$, uniform in $t_c$. Round rotations span the tangent spaces globally.

Apply this estimate to each $D_2^{\le N+1} F$ at $\tau'=\tau_0$ using §3 and (3) through order $2N+1$. The result gives primed initial data bounds for $D_1^{\le j}F$ at any first point. Now evolve in the primed slot using (3) again, which is independent of the first point. Operators in opposite slots commute. The outcome for independent radii is
\[
 |D_1^{\le j}D_2^{\le j}F|\le C_j L_\tau^{3/2}L_{\tau'}^{3/2}.       \tag{6}
\]
This controls derivatives taken in opposite slots before restriction. Diagonal derivatives of the Wick square would retain only particular sums of these terms.

## 6. Convergence, packets and localized Fourier tails

For $K=D_vD_{v'}F$, the transport equation in the first slot is
\[
 (\partial_\tau-X)K=\tfrac12 D_{v'}
    [P_1F-c_A\partial_\tau F+(\mathcal L_\tau-X^2)F] .
\]
There is the corresponding equation in the other slot. Each right side, including any fixed number of derivatives, has magnitude at most $C_j w_i L_\tau^{3/2}L_{\tau'}^{3/2}$ by (3), (4) and (6). In particular $\mathcal L_\tau-X^2$ is $O(w)$ with smooth coefficients even at the rotation axis.

Evaluate $K$ at $\tau=\tau'=T$ and $t=v-T,t'=v'-T$. The derivative in $T$ at fixed $v,v'$ is the sum of the two left sides. Its bound is integrable with tail $C_j L_T^3 e^{-2\kappa T}$, also after differentiating in $v,v'$ and rotating the angles. Hence a smooth uniform limit exists, depending by stationarity only on $v-v',y,y'$. To change to offsets $s,s'$ integrate along each of the two transport directions over bounded lengths, holding $v,v'$ fixed. The same error bound applies. Derivatives in the offsets at fixed $v,v'$ are themselves transport derivatives, with the same estimates. Returning to $t,t'$ proves (1).

For instance take the first point fixed on a slice, and in the second use a small separation $z$ in $t$ and a regular two-dimensional angular chart, optionally including a bounded $\tau$ offset. Denote the resulting $K$ by $K_{\epsilon,\theta}(z)$, and its limit from (1) by $K_{0,\theta}(z)$. More generally any fixed smooth chart in these offset variables works, with density absorbed in the test. For a smooth compactly supported mollifier of mass one, scaled by $\delta$ in $k$ separation dimensions, (1) gives
\[
 \langle K_{\epsilon,\theta},\chi_\delta\rangle\ \longrightarrow
 P_\delta(\theta)=\int K_{0,\theta}(\delta z)\chi(z)\,dz,
 \qquad |P_\delta-K_{0,\theta}(0)|\le C\delta\int |z|\,|\chi(z)|\,dz .
\]
The very same inequality bounds
$|\langle K_{\epsilon,\theta},\chi_\delta\rangle-K_{\epsilon,\theta}(0)|$
uniformly for sufficiently small $\epsilon$, by the first derivative estimate. Thus the required iterated limsup is zero. No fixed nonzero additive displacement of $r$ across the boundary is involved.

For an independent Fourier formulation take a fixed smooth compactly supported cutoff $\eta$ equal to one near the packet. Integrate by parts with $(1-\Delta_z)^m$. The $C^{2m}$ bounds of (1) give
\[
 |\widehat{\eta K_{\epsilon,\theta}}(\xi)|\le C_m(1+|\xi|^2)^{-m},
 \qquad
 \int_{|\xi|>R}|\widehat{\eta K_{\epsilon,\theta}}|\,d\xi
 \le C'_m R^{k-2m}\quad (R\ge1,\ 2m>k).
\]
This estimate concerns the **interior subtracted** kernels. Taking a finite regular atlas makes the local conclusions uniform on closed angular intervals including the pole. In particular a separate distributional identification on the whole pair of spheres with a continuous function gives pointwise equality everywhere. This avoids applying angular point evaluation to either singular kernel alone.

## 7. The trace and the physical component

Both $W$ and the diagonal wave defect are stationary and axisymmetric. Applying the diagonal chain rule to (6), the first two $\tau$ derivatives and the round angular Laplacian of $W$ are $O(L_\tau^3)$. Since $d\tau/dr=A/\Delta$,
\[
 \Sigma\Box W=\partial_r(\Delta W_r)+\Delta_{S^2}W
 =2r W_\tau+\frac{A^2}{\Delta}W_{\tau\tau}+\Delta_{S^2}W.
\]
Here the small factor is $\epsilon^2/|\Delta|=\epsilon/(2d-\epsilon)$. This proves (2). The bound on $W$ alone would not have sufficed.

In these same coordinates the exact metric component is
\[
 4g_{vv}=\Sigma b(B^{-1}-1)
       +\frac{A^2 B}{\Sigma}\sin^2\theta\,(\Omega-\gamma)^2=O(\epsilon^2).
\]
For $D_{\mu\nu}=[\nabla_\mu\nabla_{\nu'}F]$ the diagonal chain rule yields
$2g^{\mu\nu}D_{\mu\nu}=\Box W-[(\Box_1+\Box_2)F]$.
The second term on the right is bounded by (3) after undoing the factor $-b\Sigma$. Thus the minimal stress term $-g_{vv}g^{\mu\nu}D_{\mu\nu}/2$ tends uniformly to zero. A smooth local geometric tensor in the prescription has vanishing limiting component as well. In a regular outgoing chart $(u,r,\tilde\phi=\phi-\int a\,dr/\Delta)$,
\[
 2D_v=(\Delta/A)\partial_r|_{u,\tilde\phi}+
             (\Omega-a/A)\partial_{\tilde\phi}.
\]
Both coefficients vanish linearly and the rotation field is smooth at the axis. This costs $O(\epsilon^2)$ for a smooth stationary local tensor. Consequently for the real minimally coupled scalar and the stated open-domain input the limiting point-split stress is $K_\infty(0,y,y)$. This conclusion does not assert smoothness of that state on the Cauchy horizon, or any result for other components or backreaction.
