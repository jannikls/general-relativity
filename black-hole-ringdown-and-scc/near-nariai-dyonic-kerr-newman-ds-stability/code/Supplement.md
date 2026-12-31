# Mathematical supplement to Nonlinear Stability of Near-Nariai Finite-Spin Dyonic Four-Dimensional Kerr–Newman–de Sitter Black Holes

Jannik Schilling · 30 December 2026 · Version 1.0

This supplement retains the expanded calculations with their local notation. Read it alongside [the journal text](manuscript.pdf). Section VI there derives all four curvature and optical rows. Section VIII spells out the passage to optical data, and Section IX treats the generator estimates. The graph domains and the joint commutators appear in Sections IV and X. The statement of the nonlinear result is Theorem A. The finite computations concern the individual estimates identified below. Independent expert assessment of the entire argument remains outstanding.

**Abstract.** We study the source-free Einstein–Maxwell equations at fixed positive cosmological constant on a near-Nariai finite-spin dyonic block. The cosmological and event horizons are separated by one to three percent of the event radius. [Hintz (2018)](https://arxiv.org/abs/1612.04489) already treats large subextremal charges and both electric and magnetic charge at sufficiently slow rotation. The question here is whether stability can be proved on a specified box away from zero spin. We present a proposed proof combining a computer-assisted radiative mode exclusion, an optical rigidity argument, and a tame inverse for a fourteen-component wave system. A separate damping calculation gives a strict subsidiary strip of depth \(2^{-16}\) in event units. The argument for the nonlinear limit uses a local gap of unspecified size. The count for the full gauge-fixed wave operator reduces to the vector wave count plus one scalar mode. We prove a qualitative gap modulo gauge by comparing moving clusters. The numerical count and gap for the full operator remain open.

**Proposed theorem.** Fix a reference member with arbitrary charge angle and
\[
  (r_-/r_+,r_c/r_+,a/r_+)\in
     [.21,.22]\times[1.01,1.03]\times[.20,.21].
\]
On the extended product of §1, smooth constrained data sufficiently close in spatial \(H^{86068}\) admit a smooth forward development converging exponentially, in a suitable identification, to another Kerr–Newman–de Sitter member with the same cosmological constant and the prescribed electric and magnetic fluxes. The limiting parameters may leave the closed box. The assertion concerns the extended exterior and the two future collars. It makes no claim about the Cauchy horizon, the degenerate limit, or general finite spins.

In the notation of §2 a 32 by 32 by 32 Arb subdivision gives
\[
 .46813\le a/M\le .50154,\quad
 .70998\le \sqrt{Q^2+P^2}/M\le .74490,\quad
 .14812\le\Lambda M^2\le .15149 .
\]
These are outer enclosures from substituting each subbox in the formulas of §2 and rounding outwards at \(10^{-5}\) (independent/block.py). The middle ratio uses the charge **numerators**. Fluxes differ by the factor \(\Xi\).

**Reading the proof.** Sections 1–4 and 5–10 are the two parts of the nonlinear argument. Intervening chapters supply its inputs. Equation numbers are local to the chapter except for that continuous sequence and explicitly named references. Lower-case symbols for magnetic flux, azimuthal number, auxiliary separation constants and local frequencies change with chapter. Time units and the chart are specified at each change. The sign convention is \(e^{-i\sigma t}\), so growing modes have positive imaginary frequency. The separation calculation follows [Hintz](https://arxiv.org/abs/2609.33661), [Yoshida](https://arxiv.org/abs/2610.20500) and [Zhao](https://arxiv.org/abs/2610.22274). We give the formulas and proofs used here. Standard local pseudodifferential calculus, Sobolev theory, finite-time hyperbolic theory, complex analysis and analytic Fredholm theory are background.

The computational claims concern the specified polynomial identities and interval inequalities. The optical, spectral and nonlinear implications require mathematical review. Lean checks auxiliary algebra, with analytic hypotheses left as hypotheses. No proof assistant certifies the proposed theorem.

# The nonlinear submersion on the charged product

## 1. Statement and inputs

Fix physical \(\Lambda>0\), signature \((-+++)\), and a reference \(p_0\) with
\[
 (x,c,\hat a)=(r_-/r_+,r_c/r_+,a/r_+)\in
 [0.21,0.22]\times[1.01,1.03]\times[0.20,0.21].
\]
The charge numerator vector may point in any direction. The initial data are smooth up to both ends of a slice **extended a little past both horizons**, on the whole sphere. Take the source-free Einstein–Maxwell constraints with the signs in §§3–4. For smooth data it suffices to impose smallness in \(H^{86068}\) on all components. The collars can be fixed small before taking this neighborhood.

**Conditional theorem.** Under the center hypothesis below there is a smooth tame residual map with a continuous tame family of linear right inverses of its differentials on an open neighborhood, including points of nonzero residual. On a fixed splitting the differentials are bijective on smooth scales. The loss parameter \(d=72\) suffices over all orders. For sufficiently close constrained data its zero gives a smooth future Einstein–Maxwell solution on this product. In the gauges constructed below, at late times
\[
             (g,F)=(g_p,F_p)+(h,du),\qquad (h,u)\in X^\infty_\alpha
\]
for a nearby physical \(p=(M,a,e,m)\) at the same \(\Lambda\). Here \((e,m)\) are exactly the electric and magnetic fluxes of the initial data. The local positive rate \(\alpha\) bounds the full wave remainder. One can give the resulting fields a common positive decay rate on a finite cover.

The hypothesis for this implication is the following precise center statement. Every smooth forward generalized polynomial mode of the gauge-fixed wave operator with \(\Im\sigma\ge0\) lies in the kernel of the linearized gauge, and is a sum of the three flux-compatible parameter variations in §5 and a lifted infinitesimal gauge. The parameter map on the total space of such modes is well-defined and onto \(\mathbb R^3\) in the real structure. Gauge generators need only be smooth and admit cutoff. This clause is the interface to the separate mode and rigidity arguments. The analytic implication below does not assert that clause. Stationary Fredholm theory, high energy, the cluster rows and the estimates for the actual time-dependent differential are proved here. Local calculus, finite-time energy and a direct Nash–Moser iteration are the analytic tools. For the Einstein–Maxwell gauge and parameter method see [Hintz, §§8–9](https://arxiv.org/pdf/1612.04489#page=91).

## 2. A stationary family and a single global one-form

Write \(H=\Lambda/3\), \(\Xi=1+Ha^2\), \(Q=\Xi e,\ P=\Xi m\), treating \(P\) in this section as a magnetic numerator. The radius \(L=r_+\) and the other lengths are physical. For clarity, set
\[
 d_0=1+x+c,\quad W=1+x+x^2+cd_0+\hat a^2,\quad
 L=(HW)^{-1/2},\quad a=L\hat a,\quad
 (Q^2+P^2)/L^2=xcd_0/W-\hat a^2.
\]
The last expression exceeds 0.085 even with \(x=.21,c=1.01,d_0=2.22,W=3.63,\hat a=.21\) used as separate adverse bounds. Choose \(M\) by \(\Delta(L)=0\), where
\[
 A=r^2+a^2,\quad z=\cos\theta,\quad S=1-z^2,\quad R=r^2+a^2z^2,\quad
 Y=1+Ha^2z^2,\qquad
 \Delta=A(1-Hr^2)-2Mr+Q^2+P^2 .
\]
Then \(\Delta=-H(r-xL)(r-L)(r-cL)(r+d_0 L)\) by the coefficients. Simplicity gives smooth labeled roots on an open physical parameter neighborhood, including at the edges of the closed box. We use \((M,a,e,m)\) there with the positive spin axis aligned. Variations in these coordinates include
\[
    \dot N=\Xi\dot q+2Ha\dot a\,q,\qquad
    N=(Q,P),\quad q=(e,m).                                          \tag{1}
\]
In particular a fixed-flux spin change has a nonzero component along the charge numerator vector.

Use the abstract product \(\mathcal O=[0,\infty)_t\times X\),
\(X=[-\epsilon,1+\epsilon]_y\times S^2\), \(0<\epsilon\le .01\).
Set \(r=L+(r_c-L)y\). Use the physical starred time \(T=L_0t\), with \(L_0=r_+(p_0)\) fixed, and the starred angle \(\phi\). For each member use the coordinate construction below. Explicitly, let \(r_0\) maximize \(\Delta/A\) in the exterior,
\[
 \tau=(r_c-L)\partial_r\log\!\left(\frac{H(r-r_-)(r-r_{\rm neg})}{A}\right)_{r_0},
 \quad b=1-2y+\tau y(1-y),\quad \omega=a\Xi/A(r_0).
\]
Here \(r_{\rm neg}\) is the negative root. The nondegenerate maximum makes \(r_0\) smooth, and differentiating \(\Delta/A\) there gives \(b(r_0)=0\). On the open exterior
\[
 dT=dt_{\rm BL}+bA\,dr/\Delta,\qquad
 \eta=d\phi+\omega dT=d\phi_{\rm BL}+ba\Xi\,dr/\Delta .
\]
Put \(\lambda_1=dT-aS\eta/\Xi,\ \lambda_2=A\eta/\Xi-a\,dT\). With symmetric metric products, the member in regular coordinates is
\[
 g_p=-\frac{\Delta}{R}\lambda_1^2+2b\lambda_1\,dr+
 R\frac{1-b^2}{\Delta}dr^2+\frac{R}{YS}dz^2+\frac{YS}{R}\lambda_2^2 .
                                                                    \tag{2}
\]
Indeed the first BL form is \(\lambda_1-bR\,dr/\Delta\), the second is \(\lambda_2\). The apparent radial quotient extends by factoring \(y(1-y)\). The event and cosmological values of \(b\) are \(+1,-1\). These are the future advanced and retarded extensions respectively. At the axes \(S\,d\phi\) is smooth and
\(Y A^2/(R\Xi^2)-R/Y=O(S)\), smoothly divisible by \(S\). Extract \(R/Y\) times the round sphere metric. The remaining polar terms are smooth in disk charts. The density in \(T,r,z,\phi\) is \(R/\Xi\) in absolute value. With the round density factored out the metric stays nondegenerate everywhere.

Orient by \(dT\wedge dr\wedge\Omega\) where \(\Omega=-dz\wedge d\phi\) is the fixed round area form pulled back by the product projection. The global reduced potential is
\[
 A_p=-\frac{Qr}{R}\lambda_1-\frac{Pz}{R}\lambda_2+m z\,d\phi,\qquad
 F_p=m\Omega+dA_p .                                                 \tag{3}
\]
Only the **combined** expression for \(A_p\) is global. Its \(d\phi\) coefficient is \(S(Qra-Pza^2)/(\Xi R)\). Its \(dT\) coefficient is smooth in \(z\). The radial addition in transforming the BL electric potential is \(Qr b\,dr/\Delta\), locally closed, and the magnetic potential acquires no such term. Equation (3) follows by differentiation on the ordinary charts and extension. There is no Dirac string in this reduced one-form.

To check the flux conventions set \(U=dr\wedge\lambda_1,\ V_2=-dz\wedge\lambda_2\),
\(C=(r^2-a^2z^2)/R^2,\ B=2arz/R^2\). Then
\[
 F_p=(QC-PB)U+(QB+PC)V_2,\qquad *_p U=V_2,\quad *_p V_2=-U .
\]
Thus \(*_p F_p\) has the same two-form formula with numerators \((-P,Q)\) at the same metric. Both forms are closed and their sphere integrals divided by \(4\pi\) are \(m,e\), respectively for \(F_p,*_p F_p\). These identities and the field equations can be checked directly by the rational function calculation in analysis/knds.cpp. It forms the Christoffel symbols from (2) with \(b=\omega=0\) on the BL chart and computes Ricci, stress, divergence and the Hodge dual, then checks the metric and both potential pullbacks with arbitrary \(b,\omega\) in the Jacobian. The Jacobian uses \(b=b(r)\) and constant \(\omega\) for an actual coordinate change. The calculation is in characteristic zero with independent parameters. Tensoriality applies on both sides where \(\Delta\ne0\), or one can use rational continuation after pullback. Smoothness then gives the equations on the horizons and axes.

At the center \(t\) is the center's event time. Near it the conversion from each member's event time is by a smooth constant factor close to one. The stationary theory is preserved by this change, with the corresponding scaling of the Mellin frequency and the weight. More explicitly, physical \(g,F\) pull back to \(L^2g_{\rm ev},LF_{\rm ev}\) in that member's event coordinates. Use its unit field \(V_p=L^{-1}V_{\rm ev}\) and rates \((\lambda_p,\mu_p)=L^{-1}(\lambda_{\rm ev},\mu_{\rm ev})\) componentwise, from the subsidiary estimate. This gives conjugate homogeneous wave equations by scaling the metric and potential unknowns by \(L^2,L\), and the two equation rows by \(1,L^{-1}\). The open contour and strict geometric margins allow a smaller neighborhood with one fixed contour in \(t\). We hold both \(L_0\) and the physical cosmological constant fixed when differentiating.

## 3. Gauged map, closure and symbols

Take a smooth \(\chi(t)\) equal to zero through time 1 and one from time 2 on. A subscript 0 on family fields denotes \(p_0\). Define
\[
 \bar g=g_0+\chi(g_p-g_0),\quad \bar A=A_0+\chi(A_p-A_0),\quad
 g=\bar g+h,\quad A_{\rm tot}=\bar A+u,\quad F=m\Omega+dA_{\rm tot}.
                                                                    \tag{4}
\]
In particular
\[
 F=F_0+(m-m_0)\Omega+\chi\,d(A_p-A_0)+d\chi\wedge(A_p-A_0)+du.
\]
This construction is global, has \(dF=0\) identically even off shell and realizes magnetic flux \(m\) throughout. The early background with the changed monopole need not solve the equations. The discrepancy for \(h=u=0\) is confined to bounded time. Since \(H^2(\mathcal O)=\mathbb R\) is detected by a sphere, the representation loses no closed field at the prescribed period.

Write \(\bar\nabla=\nabla^{\bar g}\), and use the following gauge violations, including the finite source \(\theta(\beta)=\sum_{j=1}^k\beta_j\theta_j\) chosen in §5, supported in \(1\le t\le2\).
\[
 \begin{aligned}
 W_b&=g_{bd}g^{ij}(\Gamma(g)^d_{ij}-\Gamma(\bar g)^d_{ij}),\\
 L_A&=g^{ij}\bar\nabla_i (A_{\rm tot}-\bar A)_j=g^{ij}\bar\nabla_i u_j,\qquad
 (c_g,l_g)=(W,L_A)+\theta(\beta).
 \end{aligned}                                                       \tag{5}
\]
The Maxwell contraction uses the inverse of the actual metric and the **connection of the reference**. For \(h=u=0\) the unsourced gauges vanish for every parameter, even during the interpolation. At late times the full violations vanish on the entire four-parameter family for every \(\beta\).

Set \(G_gk=k-\frac12g\operatorname{tr}_g k\), \(J_b=\nabla^a F_{ab}\), and
\[
 \mathcal R=\operatorname{Ric}(g)-\Lambda g-2\mathcal T,\qquad
 \mathcal T_{ab}=F_{ac}F_b{}^c-\tfrac14g_{ab}F_{cd}F^{cd}.
\]
All unbarred derivatives and index moves use \(g\). With \(V=V_p\) as a smooth prescribed field on the product, \(v=g(V,\cdot)\) and the fixed damping constant \(e_d=2^{-33}\), use the row normalization,
\[
 \begin{aligned}
 Z(c)&=v\odot c-e_d g\,c(V),\\
 D_{g,p}(c,l)&=(-2\nabla_{(a}c_{b)}+2\lambda_p G_gZ(c)_{ab},
                              -dl+\mu_p v l),\\
 \mathcal N(x)&=(2\mathcal R,-J)+D_{g,p}(c_g,l_g),\qquad
 x=(p-p_0,\beta,w),\quad w=(h,u).
 \end{aligned}                                                       \tag{6}
\]
Here \(\odot\) and parentheses include the factor \(1/2\). The chosen \(V_p\) exists smoothly by the simple maximum and the removable quotients in the transport calculation and subsidiary estimate. It stays future timelike in a small low neighborhood. Unit normalization and geodesicity are used at the stationary family only.

**Full derivative of the gauge.** For a parameter direction \(\pi\), source direction \(\zeta\), and remainder direction \((k,f)\), set \(b_g=\chi g'_p\pi,\ b_A=\chi A'_p\pi,\ K=b_g+k\). Then
\[
 \begin{aligned}
 \delta F&=\pi_m\Omega+d(b_A+f),\qquad \delta g^{ij}=-K^{ij},\\
 \delta W_b&=(K_{bd}g^{ij}-g_{bd}K^{ij})(\Gamma_g-\Gamma_{\bar g})^d_{ij}
 +g_{bd}g^{ij}(\Gamma'_g[K]-\Gamma'_{\bar g}[b_g])^d_{ij},\\
 \delta L_A&=-K^{ij}\bar\nabla_i u_j+
 g^{ij}\big(\bar\nabla_i((b_A+f)-b_A)_j-\Gamma'_{\bar g}[b_g]^d_{ij}u_d\big).
 \end{aligned}                                                       \tag{7}
\]
In particular, writing \(\mathcal E(g,F)=(2\mathcal R,-J)\) and taking its variation at the *current* pair, the equation part of the differential is
\[
 \mathcal E'_{g,F}(K,\delta F)
  +D_{g,p}\big((\delta W,\delta L_A)+\theta(\zeta)\big)
  +(\delta D)(c_g,l_g).
\]
To specify the last term hold \((c,l)\) fixed, put \(\dot V=V'_p\pi\),
\(\dot v=K(V,\cdot)+g(\dot V,\cdot)\), and let dots on the rates denote the corresponding family variations. Then
\[
 \begin{aligned}
 \dot Z&=\dot v\odot c-e_d(K\,c(V)+g\,c(\dot V)),\\
 \dot G Z&=-K\operatorname{tr}_g Z/2+g K^{ab}Z_{ab}/2,\\
 (\delta D)_1(c,l)_{ab}&=2\Gamma'_g[K]^d_{ab}c_d+
       2\dot\lambda_p(G_g Z)_{ab}+2\lambda_p(\dot G Z+G_g\dot Z)_{ab},\\
 (\delta D)_2(c,l)&=(\dot\mu_p v+\mu_p\dot v)l .
 \end{aligned}
\]
Setting \(k=f=0\) gives the finite columns, including the damping variation even before the ramp at a nonsolution. Formula (7) uses
\(2\Gamma'_g[K]^d_{ij}=g^{de}(\nabla_i K_{je}+\nabla_j K_{ie}-\nabla_e K_{ij})\).
The \(b_A\)'s cancel in the gauge even for nonzero \(u\). In the field equation \(d b_A\) includes \(d\chi\wedge A'_p\pi\). At the stationary pair with zero remainder the \(w\)-derivative of (5) is precisely \((\operatorname{div}_{g_p}G_{g_p} k,\operatorname{div}_{g_p} f)\). A pure parameter derivative of the gauge there is zero.

**Principal part at arbitrary iterates.** Use \(\partial\mapsto\xi\) without \(i\), and put \(q_\xi=g^{ij}\xi_i\xi_j,\ j_b=\xi^i k_{ib},\ t_k=\operatorname{tr}_g k,\ l_f=\xi^if_i\). For a variation of \(w\), the principal rows before the insertion are
\[
 \xi_a j_b+\xi_b j_a-q_\xi k_{ab}-\xi_a\xi_b t_k,\qquad
 -q_\xi f_b+\xi_b l_f .
\]
These follow by varying the coordinate Ricci formula and \(\nabla^a(dA_{\rm tot})_{ab}\). Stress contains at most one potential derivative. The connection variation in \(J\) contains one metric derivative. Formula (7) gives the gauge symbols \(j_b-\xi_b t_k/2,l_f\). The connection in \(L_A\) has no \(w\)-variation, and \(-K^{ij}\bar\nabla_i u_j\) is order zero in \(K\). Thus (6) adds exactly the cancelling terms and the result is \(-q_\xi I_{14}\), with both mixed second-order blocks zero. The same calculation in the second jets gives the quasilinear form \(-g^{ij}\partial_i\partial_j w\) plus lower jets and prescribed coefficients. After linearization coefficients depend at most on the second jets of \(w\).

In physical coordinates the inverse of (2) gives \(R g_p^{-1}(dT,dT)=-A^2(1-b^2)/\Delta+a^2 S/Y<0\), with the same sign for the dimensionless time. At the end faces \(\Delta/R<0\) and \(g_p^{-1}(dT,dr)=bA/R\) is positive at the small-radius face and negative at the large one. Thus \(dt\) is temporal and both outward conormals pair negatively with \(dt\) under \(g_p^{-1}\). The exits are spacelike future outflow. Compactness in the spatial variables and low-order Sobolev embedding on unit slabs preserve all three strict signs for (4). These facts give the ordinary forward Cauchy problem on finite slabs, with no free boundary conditions at the two exits. In particular for the linearized equations one may extend the coefficients and solve locally beyond the faces, then restrict by domain of dependence and iterate in time. No sign condition on the normal to the *old horizon location* is needed in the perturbed metric.

## 4. Data and trace rows

Write the geometric data as \(\mathfrak d=(\gamma,K_X,E_X,B_X)\) with induced metric \(\gamma>0\), \(K_X=\frac12\mathcal L_n g|_{TX}\) for the future unit normal, \(E_X=\iota_nF|_{TX}\) and \(B_X=F|_{TX}\). Orient \(X\) by the future normal first. The Maxwell constraints are \(d_XB_X=d_X(*_\gamma E_X)=0\), and the Einstein constraints are the vanishing normal rows of \(G_g\mathcal R\) expressed by Gauss–Codazzi. With these conventions they read
\[
 \operatorname{Scal}_\gamma+(\operatorname{tr}K_X)^2-|K_X|^2
       =2\Lambda+2(|E_X|^2+|B_X|^2),\qquad
 \nabla^j K_{X,ji}-\partial_i\operatorname{tr}K_X=2B_{X,ij}E_X^j
\]
where the two-form norm has the factor \(1/2\). The restriction of \(*_g F\) is \(-*_\gamma E_X\). Define the two data numbers on one fixed interior sphere by
\[
  m_{\mathfrak d}=(4\pi)^{-1}\int B_X,\qquad
  e_{\mathfrak d}=-(4\pi)^{-1}\int *_\gamma E_X.                       \tag{8}
\]
Closedness gives radius independence. In spacetime the corresponding first variation is
\[
 \delta(*_g F)=*_g\left(\delta F+\tfrac12\operatorname{tr}_g K\,F-
                      K^\sharp\!\cdot F\right),\quad
 (K^\sharp\!\cdot F)_{ij}=K_i{}^aF_{aj}+K_j{}^aF_{ia}.
\]
It follows from differentiating the density and the two inverse metrics. This term matters even at fixed coordinate two-form.

Use a scalar output \(m-m_0\) with target \(m_{\mathfrak d}-m_0\). Construct the following **fixed** desired traces for \(w=(h,u)\), independent of the trial parameters. Use \(m_{\mathfrak d}\) in this construction. They must give the geometric data when the scalar row is solved.

* Near the slice take Gaussian coordinates of the **reference** metric \(g_0\), extending the product slightly for this construction at the edges. Call the normal coordinate \(s\) and its index 0. Prescribe \(g_{00}=-1,\ g_{0i}=0,\ g_{ij}=\gamma_{ij}\), \(\partial_0 g_{ij}=2K_{X,ij}\) on the slice. These coordinates agree with the desired unit normal there. The metric away from the slice need not be Gaussian.
* Put \(B'=B_X-(m_{\mathfrak d}\Omega+dA_0)|_X\). It is closed with zero sphere period. In the fixed spatial product write \(B'=dy\wedge b_y+c_y\), with \(b_y,c_y\) angular forms of degrees one and two. Set \(u_0=0\) (the normal component) and
\[
 u|_{TX}=a_*+\int_{y_*}^y b_\rho\,d\rho,\qquad
 d_{S^2}a_*=c_{y_*}.
\]
Pull back the angular one-form from the fixed sphere. Take \(a_*=d^*\Delta_{S^2}^{-1} c_{y_*}\) on the complement of the harmonic form. Since \(\partial_y c_y=d_{S^2} b_y\), this is a primitive on all of \(X\). Choose
\[
       \partial_0 u_i=E_{X,i}-(m_{\mathfrak d}\Omega+dA_0)_{0i}
                                    +\partial_i u_0 .
\]
The term \(\Omega_{0i}\) is retained in the Gaussian chart.
* Impose \(W=L_A=0\) on the slice, where \(\bar g=g_0,\bar A=A_0,\theta=0\). In the coordinate expression
\[
 W_b=g^{ij}(\partial_i g_{jb}-\partial_b g_{ij}/2-
                       g_{bd}\bar\Gamma^d_{ij}),\qquad
 L_A=g^{ij}(\partial_i u_j-\bar\Gamma^d_{ij}u_d),
\]
the unsolved derivatives \((\partial_0 g_{00},\partial_0 g_{0i},\partial_0 u_0)\) enter with diagonal entries \((-1/2,-1,-1)\), the middle entry repeated three times. Thus evaluate the rows with these derivatives set to zero, then use twice the first result and once the others as the missing derivatives. The known part includes all reference connection terms.

These unique jets patch because the normal, induced tensors and the gauge conditions are intrinsic and the fixed Gaussian chart transitions are spatial. Subtract the known metric reference jet and transform the pair of jets to the fixed product frame, using the full first jet transformation, including derivatives of the change of frame. In particular \(\partial_t\) generally has shift. Denote the prescribed pair by \(I(\mathfrak d)\), in the order \((w,\partial_t w)|_{t=0}\). At the background data \(I=0\). The construction is smooth tame. Indeed the sphere restriction costs at most one spatial order, inversion on the round sphere gains one for the primitive, radial integration is bounded at each integer order, and the remaining differentiations are first order. Matrix inversion, change of frame and multiplication obey the ordinary local tame product estimates. For instance measuring all spatial inputs in \(H^{s+4}\) suffices for \(H^{s+1}\oplus H^s\) wave traces at high \(s\). The formulas using one fixed sphere and harmonic projection extend smoothly to unconstrained data, where no geometric realization is claimed.

The map and its target are therefore
\[
 \Phi(x)=(\mathcal N(x),\gamma_0 w,m-m_0),\qquad
 y_{\mathfrak d}=(0,I(\mathfrak d),m_{\mathfrak d}-m_0),\qquad
 \gamma_0 w=(w,\partial_t w)|_{t=0}.                                 \tag{9}
\]
One may write the electric parameter \(e=e_{\mathfrak d}+\eta_e\) by translation. We use \(e\) directly. There is **no additional electric output equation**. At a solution §10 will give \(\eta_e=0\). A second external row would spend a control already needed by the wave problem for arbitrary forcings.

# D. Explicit subsidiary damping on the near-Nariai finite-spin dyonic block

**Theorem D.** Take any point of the closed product in Lemma D.2 and any angle of the physical charge vector. On
\(X=[-.01,1.01]_y\times S^2\) use the stationary coordinates, field \(V\) and gauge rows fixed below. In event units take
\[
 N=400,\qquad z=q_* = 2^{-16},\qquad e_d=z^2/2=2^{-33},
 \qquad \lambda=\mu=10^{16}.
\]
For \(k\ge1\) and smooth complex spacetime sections, smooth up to both exits,
\[
 BD(c,\ell)=0,\quad(\partial_{t_*}+i\sigma)^k(c,\ell)=0,\quad
 \Im\sigma>-2^{-16}\quad\Longrightarrow\quad (c,\ell)=0 .
\]
Time differentiation is in stationary coordinates. There is no condition on initial, horizon, axis or exit data. The proof gives a forced slab estimate with the entire incoming first jet. The strip endpoint is open.

We verify the choices of \(N,z\) on the continuous block, calculate metric derivatives in a scaled regular chart and absorb the resulting costs separately. All geometric enclosures in this chapter are computed from the metric, field, damping prescription and input box by the accompanying source damping/damping.cpp. The differential and integration identities are proved here. The interval code evaluates the indicated scalar and tensor bounds.

We work with signature \((-+++)\), \(\Box=\nabla^a\nabla_a\), and \([\nabla_a,\nabla_b]Y^c=R^c{}_{dab}Y^d\), where \(\mathrm{Ric}_{db}=R^a{}_{dab}\). Parentheses on indices and \(\odot\) include the factor \(1/2\).

## Lemma D.1. The composition and the differentiated identities

Let \(\mathsf T k=k-\tfrac12g\,\mathrm{tr}_g k\), so \(\mathsf T^2=I\) in dimension four. In this section \(c\) is a spacetime one-form. Put \(v=V^\flat\), \(Z(c)=v\odot c-e_dg\,c(V)\). Then
\[
\begin{aligned}
 D(c,\ell)&=(-2\nabla_{(a}c_{b)}+2\lambda\mathsf T Z(c)_{ab},
                  -d\ell+\mu v\ell),\\
 B(k,\alpha)&=(\nabla^a(\mathsf T k)_{ab}-4F_b{}^a\alpha_a,
                   \nabla^a\alpha_a).
\end{aligned}
\]
The trace-reversed symmetrized derivative contributes
\[
 -\Box c_b-\nabla^a\nabla_b c_a+\nabla_b\nabla^a c_a
 =-\Box c_b-\mathrm{Ric}_b{}^d c_d .
\]
Indeed \(g^{aj}[\nabla_j,\nabla_b]c_a=-g^{aj}R^d{}_{ajb}c_d=\mathrm{Ric}_b{}^d c_d\). The two trace reversals on the correction cancel. Both rates are spacetime constants. This proves the differential identity
\[
 \boxed{
 BD(c,\ell)=\begin{pmatrix}
 -(\Box+\mathrm{Ric}^\sharp)c_b+2\lambda\nabla^a Z(c)_{ab}
       +4 F_b{}^a(\nabla_a\ell-\mu v_a\ell)\\
 -\Box\ell+\mu\nabla^a(v_a\ell)
 \end{pmatrix}.}
 \tag{D.G1}
\]
It holds before any equations or mode hypotheses on the input. In particular the off-diagonal derivative is present and the bottom row is independent of \(c\).

For the application to wave poles, set \(\mathcal J_b=\nabla^aF_{ab}\), \(\mathcal T_{ab}=F_{ac}F_b{}^c-g_{ab}F_{ij}F^{ij}/4\), \(\mathcal R=\mathrm{Ric}-\Lambda g-2\mathcal T\). Closure of \(F\) gives \(F^{ac}\nabla_a F_{bc}=\nabla_b(F^{ac}F_{ac})/4\) by contraction of the cyclic identity. Thus \(\mathrm{div}\,\mathcal T=F_b{}^a\mathcal J_a\). The identity \(\mathrm{div}\,\mathcal J=0\) follows by commuting partial derivatives on the antisymmetric density \(\sqrt{|\det g|}F^{ab}\). Contracted Bianchi and \(\mathrm{tr}_g\mathcal T=0\) give \(B(2\mathcal R,-\mathcal J)=0\) for any such pair. Differentiate this identity at an Einstein–Maxwell solution along \((k,d\alpha)\). The variation of \(B\) multiplies the zero background rows, giving \(BE=0\) for the full variation \(E=(2\mathcal R',-\mathcal J')\), including the metric dependence in \(\mathcal J\). Consequently \(BP=BD C\) for \(P=E+DC\), \(C(k,\alpha)=(\mathrm{div}\,\mathsf T k,\mathrm{div}\,\alpha)\). This last application uses the background field equations. The exclusion for (D.G1) itself uses only the smooth coefficients and the geometric estimates below.

## Lemma D.2. Event units and the regular slice

Write \(L=r_+\), \(x=r_-/L\), \(c_h=r_c/L\), \(a=a_{\rm phys}/L\) on the closed product
\[
 [.21,.22]\times[1.01,1.03]\times[.20,.21].
\]
In this notation
\[
 d_0=1+x+c_h,\quad W_p=1+x+x^2+c_h d_0+a^2,\quad
 h=1/W_p=\Lambda L^2/3,\quad\Xi=1+ha^2 .
\]
The charge numerators in event units are \((Q,P_m)=\Xi(e,m)/L\) for physical fluxes \(e,m\). Their squared radius \(x c_h d_0/W_p-a^2\) lies in \((.085,1)\) by the interval tests in the function Estimates::principal. Direct evaluation at the two endpoint triples also gives \(3.50<W_p\le3.63\), by monotonicity. The minimum of \(d_0\) is \(2.22\). The bound \(3.22\) applies to \(r+d_0\) on the exterior in event units. Every angle is allowed.

Under pullback to event coordinates, \(g_{\rm phys}=L^2g,\ F_{\rm phys}=LF,\ V_{\rm phys}=L^{-1}V,\ v_{\rm phys}=Lv\), with rates \((\lambda,\mu)/L\). The connection is unchanged. For wave variations scaled by \(L^2,L\), the two gauge components scale by \(1,L^{-1}\). With these same input factors, the outputs of \(D\) scale by \(1,L^{-1}\), since \(Z\) gains \(L\) and trace reversal is unchanged. The two outputs of \(BD\) scale by \(L^{-2},L^{-3}\), including \(F_b{}^a\), which itself gains \(L^{-1}\). For physical starred time \(T_{\rm phys}=L_0 t=L t_*\) with reference length \(L_0\) fixed, \(\sigma_{\rm ev}=(L/L_0)\sigma_t\). Thus the vanishing statement and the half-plane transfer unchanged.

Hereafter \(r\) is dimensionless and \(y=(r-1)/\delta\), \(\delta=c_h-1\). Take the entire product \(-.01\le y\le1.01\) with \(S^2\). Define
\[
 \chi=\cos\theta,\quad k=\sin\theta,\quad S=k^2,\quad
 A=r^2+a^2,\quad U=\rho^2=r^2+a^2\chi^2,\quad \Theta=1+ha^2\chi^2,
\]
\[
 K=h(r-x)(r+d_0),\quad p=(r-1)(c_h-r),\quad
 D=pK,\quad H=D/A,\quad L_1=(\log(K/A))'.
\]

Equivalently \(D=(r^2+a^2)(1-hr^2)-2Mr+Q^2+P_m^2\) with \(2M=h[(1+x+c_h)(x+c_h+xc_h)-xc_h]\), by coefficient comparison. Off the horizons the Boyer–Lindquist metric is
\[
 -\frac{D}{U}\left(dt_{\rm BL}-\frac{aS}{\Xi}d\phi_{\rm BL}\right)^2+
 \frac{U}{D}dr^2+\frac{U}{\Theta}d\theta^2+
 \frac{\Theta S}{U}\left(\frac{A}{\Xi}d\phi_{\rm BL}-a\,dt_{\rm BL}\right)^2.
\]
Here \(D\) in a metric formula denotes the radial polynomial, and primes are derivatives in \(r\). The tests in Estimates::principal below use the full \(x,a,\delta\) intervals and 32 equal intervals covering the extended \(y\) range. We first use the tests on \(K\) and on the second derivative of \(D\), which are independent of any proposed critical point. They give \(K>0\) and
\[
 D''=-2K+2\delta(1-2y)h(2r+2+\delta)+2\delta^2 y(1-y)h<0.
\]
On the exterior \(D\ge0\). The derivative of \(AD'-2rD\) is \(AD''-2D<0\), and \(AD'-2rD\) changes from positive to negative. Hence \(H\) has a unique nondegenerate maximum \(r_0\) in the open exterior, smoothly dependent on the parameters. Put
\[
 E=\sqrt{H(r_0)},\qquad \tau=\delta L_1(r_0),\qquad
 \beta=1-2y+\tau y(1-y),\qquad \omega=a\Xi/A(r_0).
\]
Here \(L_1=1/(r-x)+1/(r+d_0)-2r/A\). The maximum equation \(p'+pL_1=0\) gives \(\beta(r_0)=0\). The enclosure of the critical point given in Lemma D.6 and the test \(|\tau(1-2y)|<2\) show that \(\beta\) is strictly decreasing throughout the extended interval.

Use the regular coordinates defined off the horizons by
\[
 dt_*=dt_{\rm BL}+\beta\,dr/H,\qquad
 \eta=d\phi_*+\omega dt_*=d\phi_{\rm BL}+\beta a\Xi\,dr/D .
\]
With \(\lambda_1=dt_*-aS\eta/\Xi,\ \lambda_2=A\eta/\Xi-a\,dt_*\), the metric and regularizing quotient are
\[
 g=-\frac D U\lambda_1^2+2\beta\lambda_1\,dr+
 \frac U A\mathcal C\,dr^2+\frac U\Theta d\theta^2+
 \frac{\Theta S}U\lambda_2^2,\qquad
 \mathcal C=\frac{1-\beta^2}H=
 \frac{A[4-2\tau(1-2y)-\tau^2 y(1-y)]}{\delta^2 K}.
 \tag{D.G2}
\]
The quotient is regular at both horizons by the displayed polynomial cancellation. The time-conormal sign in (D.G3) below is checked directly by substitution as in Lemma D.6. The density is \(U/\Xi\) times \(dt_*\,dr\) and the round area density. At either pole \(S\,d\phi_*\) is smooth and \(\Theta A^2/(U\Xi^2)-U/\Theta\) vanishes to first order or higher in \(S\). Extract \(U/\Theta\) times the round metric. The remaining terms are smooth in a disk chart, and the density proves nondegeneracy. For the field one has
\[
 F=(Q C_r-P_m B_r)\,dr\wedge\lambda_1
    -(Q B_r+P_m C_r)\,d\chi\wedge\lambda_2,\qquad
 C_r=(r^2-a^2\chi^2)/U^2,\quad B_r=2ar\chi/U^2 .
\]
Here \(d\chi\wedge d\phi_*\) extends as minus the round area form. This includes the magnetic period without requiring a global primitive for \(F\).

Direct inversion yields
\[
 U g^{-1}(dt_*,dt_*)=-A\mathcal C+a^2S/\Theta<0,\qquad
 U g^{-1}(dr,dr)=D,\qquad U g^{-1}(dt_*,dr)=\beta A .
 \tag{D.G3}
\]
Thus time slices are spacelike. On the two outer faces \(D<0\), and the outward conormals \(-dr,+dr\) respectively have negative pairing with \(dt_*\) by the signs of \(\beta\). They point to future outflow, using increasing \(t_*\). The strict signs also hold for every smaller fixed positive common collar. The horizons at \(y=0,1\) lie inside the manifold.

## Lemma D.3. The smooth geodesic field

Define
\[
 T_r=h(r^2+2rr_0+3r_0^2+a^2)+E^2-1,\qquad
 J=(r-r_0)\sqrt{T_r/A},\qquad G=\sqrt{\Theta-E^2}.
\]
In fact \(E^2A-D\) has a double zero at \(r_0\). Its quartic, cubic and quadratic coefficients are \(h,0,E^2-1+ha^2\), which gives the exact quotient \(T_r\) by \((r-r_0)^2\). Thus \(J^2=E^2-H\) and
\[
 J'=\sqrt{T_r/A}+J\left(\frac{h(r+r_0)}{T_r}-\frac r A\right).
\]
There are no small denominators from dividing at the critical radius. The direct tests in Estimates::principal give \(T_r>0\), \(0.0038<E<0.0127\), hence \(G>0\).

Since \(\beta J\le0\), both regular quotients have a common denominator \(E-\beta J\ge E>0\) across the two horizons.
\[
 \mathcal P=\frac{E+\beta J}{H}=\frac{1+J^2\mathcal C}{E-\beta J},
 \qquad
 \mathcal Q=\frac{J+\beta E}{H}=\beta\mathcal P+J\mathcal C .
 \tag{D.G4}
\]
The one-form of the prescription is
\[
 v=-E\,dt_*+\mathcal Q\,dr-\frac{a G}{\Theta}\,d\chi
   =-E\,dt_{\rm BL}+\frac{J}{H}\,dr+\frac{a k G}{\Theta}\,d\theta
\]
where the second expression is used off the horizons. It is smooth, stationary and closed since its three coefficients depend respectively on the parameters only, on \(r\), and on \(\chi\). In the BL formula
\[
 U g^{-1}(v,v)=A(J^2-E^2)/H+a^2S(G^2+E^2)/\Theta=-U .
\]
This holds everywhere by continuity. Set \(V=v^\sharp\) and abbreviate \(s=\sqrt A/\rho,\ t=a k/\rho\) only in the frame and geometry formulas, so \(s^2-t^2=1\). These letters inside the formulas are independent of the time coordinate. Raising the index gives
\[
 Vt_*=s^2\mathcal P-t^2 E/\Theta,\qquad
 V^r=s^2J,\qquad V^\theta=a k G/U,\qquad
 V^{\phi_*}=\frac{a\Xi}{U}(\mathcal P-E/\Theta)-\omega Vt_* .
 \tag{D.G5}
\]
In particular \(Vt_*>0\) at \(r_0\), where \(\mathcal P=1/E\), and therefore everywhere by (D.G3) and unit timelikeness. Closedness gives \(\nabla_i v_j=\nabla_j v_i\) and \(V^i\nabla_i v_j=\nabla_j(g(V,V))/2=0\). The restriction \(W=\nabla V|_{V^\perp}\) is spatial and symmetric. Finally
\[
 f=(r-r_0)^2-\chi,\qquad
 Vf=2s^2(r-r_0)J+a S G/U\ \ge 0.
 \tag{D.G6}
\]
Equality requires \(r=r_0\) and one of the two axes. There the spatial part of the flow vanishes, since \(\partial_{\phi_*}\) vanishes on the rotation axis.

## Lemma D.4. Deformation tensor and stationary orbits

Off the axes introduce the one-forms
\[
 \begin{aligned}
 a_0&=sE\lambda_1-\frac{\mathcal Q}{s}\,dr,&
 a_1&=-sJ\lambda_1+\frac{\mathcal P}{s}\,dr,\\
 a_2&=\frac{\rho G}{\Theta}d\theta-\frac{E}{\rho} k\lambda_2,&
 a_3&=\frac{\rho E}{\Theta}d\theta+\frac{G}{\rho} k\lambda_2 .
 \end{aligned}
\]
The coframe \(b_0=s a_0-t a_2=-v,\ b_1=a_1,\ b_2=s a_2-t a_0,\ b_3=a_3\) is orthonormal, with timelike first element. For example, on BL charts put
\[
 \mathsf x=dt_{\rm BL}-a S\,d\phi_{\rm BL}/\Xi,\qquad
 \mathsf y=k(A\,d\phi_{\rm BL}/\Xi-a\,dt_{\rm BL}).
\]
Then \(\mathsf x=\lambda_1-\beta\,dr/(s^2 H)\), \(\mathsf y=k\lambda_2\), and
\[
 a_0=sE\mathsf x-J\,dr/(sH),\qquad
 a_1=-sJ\mathsf x+E\,dr/(sH).
\]
Consequently \(-a_0^2+a_1^2=-s^2H\mathsf x^2+dr^2/(s^2H)\) and \(a_2^2+a_3^2=U d\theta^2/\Theta+\Theta\mathsf y^2/U\). Their sum equals (D.G2). This computation works on either side of either horizon and the regular formula supplies the values at the horizons. At the axes the moving angular coframe is used only via limits of invariant tensor identities and quadratic bounds. We check the stationary eigenvalues in a smooth disk chart below.

Here is the deformation calculation. The exterior derivatives needed in the BL basis are
\[
 d\mathsf x=-\frac{2a\chi}{U}d\theta\wedge(\mathsf y+a k\mathsf x),
 \qquad d\mathsf y=\cot\theta\,d\theta\wedge\mathsf y+
 \frac{2r}{U}dr\wedge(\mathsf y+a k\mathsf x).
\]
Set \(B=t^2\cot\theta,\ G_\theta=-ha^2 k\chi/G\). Then \(ds/s=-r t^2\,dr/A+B\,d\theta\), \(dr\wedge\mathsf x=-a_0\wedge a_1\) and \(d\theta\wedge\mathsf y=a_2\wedge a_3\). Differentiating gives
\[
\begin{aligned}
 da_0&=s r t^2 E\,a_0\wedge a_1/A-B\,d\theta\wedge a_0
                          -2a\chi sE\,a_2\wedge a_3/U,\\
 da_1&=s(J'-r t^2J/A)a_0\wedge a_1-B\,d\theta\wedge a_1
                          +2a\chi sJ\,a_2\wedge a_3/U,\\
 da_2&=r\,dr\wedge a_2/U+2r tE\,a_0\wedge a_1/U
                          -s^2 E\cot\theta\,a_2\wedge a_3/\rho,\\
 da_3&=r\,dr\wedge a_3/U-2r tG\,a_0\wedge a_1/U
                          +(G_\theta+s^2 G\cot\theta)a_2\wedge a_3/\rho.
\end{aligned}
\]
Use \(dr=s(Ja_0+Ea_1)\), \(d\theta=(Ga_2+Ea_3)/\rho\) and \(a_i(V)=(s,0,t,0)_i\). For \(i=1,2,3\) we have \(\mathcal L_V b_i=\iota_V db_i\). In the second row, differentiating both boost factors gives
\[
 \iota_V db_2=s\,\iota_V da_2-t\,\iota_V da_0+(Vs)a_2-(Vt)a_0+s\,dt-t\,ds.
\]
Substitution yields \(\mathcal L_V b_i=M_{ij}b_j\) on the three spatial indices, where
\[
 \begin{gathered}
 w_2=(rJ+a\chi G)/U,\qquad
 w_1=s^2J'-t^2 w_2,\qquad
 w_3=s^2 w_2-\frac{ha^3 S\chi}{UG},\\[2pt]
 M=\begin{pmatrix}
 w_1&0&2a\chi stJ/U\\
 0&w_2&0\\
 -2r stG/U&0&w_3
 \end{pmatrix}.
 \end{gathered}
\]
Since \(2\nabla v=\mathcal L_Vg\) and \(\mathcal L_V v=0\), the matrix of \(W\) in the dual spatial frame is
\[
 \boxed{
 W=\begin{pmatrix}
 w_1&0&\dfrac{st}{U}(a\chi J-rG)\\
 0&w_2&0\\
 \dfrac{st}{U}(a\chi J-rG)&0&w_3
 \end{pmatrix},\qquad
 d=\mathrm{div}\,V=s^2 J'+2 w_2-\frac{ha^3 S\chi}{UG}.}
 \tag{D.G7}
\]
As a check, the trace also follows from \((Uk)^{-1}(\partial_r(AkJ)+\partial_\theta(a k^2 G))\). In particular all three spatial eigenvalues enter. Away from the poles they are \(w_2\) and \((w_1+w_3\pm\sqrt{(w_1-w_3)^2+4 W_{13}^2})/2\), with the corresponding continuous limits for the unordered spectrum at the poles.

At each pole use \(X=k\cos\phi_*,\ Y=k\sin\phi_*\) with the appropriate sign \(\varepsilon=\pm1\) in \(\chi=\varepsilon\sqrt{1-X^2-Y^2}\). The spatial coordinates are \((r,X,Y)\). Equations (D.G4)–(D.G5) express the disk components as
\[
 V^{(X,Y)}=\frac{a\chi G}{U}(X,Y)+V^{\phi_*}(-Y,X).
\]
Both multipliers extend smoothly as functions of \(r,\chi\). At \(r_0,X=Y=0\) the field is \(E^{-1}\partial_{t_*}\) and \(\beta=J=0\). The metric (D.G2) is diagonal there with entries
\[
 -E^2,\quad E^{-2},\quad A_0/\Xi,\quad A_0/\Xi,\qquad A_0=A(r_0).
\]
In particular the radial coordinate vector is already orthogonal to \(V\). The spatial derivative of the spatial flow there has no radial-angular cross term. Its radial entry is \(b=J'(r_0)=\sqrt{-H''(r_0)/2}\) and its disk block is \(\varepsilon l I\) plus an infinitesimal rotation, for \(l=a\sqrt{\Xi-E^2}/A_0\). In the Lie derivative, \(V(g_{ij})=0\) by stationarity at the orbit, and \(g_{t_* i}=0\) for spatial \(i\). Hence taking half the Lie derivative on the spatial block cancels the rotation. The radial and **both** polar eigenvalues of \(W\) are
\[
 b,\quad \varepsilon l,\quad \varepsilon l.
\]
Thus \(d=b+2\varepsilon l\), and the dissipation endomorphism \(dI/2+W\) has eigenvalues \(3b/2+\varepsilon l,\ b/2+2\varepsilon l,\ b/2+2\varepsilon l\). In the split time slot the eigenvalue is \((1+z^2/2)d\) and on the additional scalar it is \(d/2\), as derived in (D.S2) below.

These formulas explain the importance of the two polar contributions to the unfavorable eigenvalue \(b/2-2l\). Lemma D.6 gives its weighted lower bound even away from the stationary point.

## Lemma D.5. Symmetric first-order system, boundary flux and derivative positivity

Use real parts of Hermitian pairings. Within the energy identities \(U\) denotes the split unknown and \(h\) the differential of the log weight. In all metric formulas \(U=\rho^2\) and \(h=\Lambda L^2/3\).

Let \(v=V^\flat\), \(g(V,V)=-1\), \(dv=0\). Then \(W_i=\nabla_i V\) is spatial, \(W_V=0\), and \(W=\nabla V\) restricted to \(V^\perp\) is symmetric. Identify spatial vectors and covectors by their positive metric. Write \(d=\mathrm{div}\,V\), and use
\[
 P\xi=\xi+\xi(V)v,\qquad
 S(u,w)=(u/z)v+w,\qquad S^{-1}c=(-z c(V),Pc).
\]
Here \(P\) denotes spatial projection only. On the split bundle the squared norm is \(|u|^2+|w|^2\) and \(\mathcal D\) is the trivial connection plus the projected Levi-Civita connection. Equivalently, on the original one-forms the squared norm is \(z^2|c(V)|^2+|Pc|^2\), with eigenvalues \(z^2,1,1,1\) relative to the positive \(V\)-frame norm. The scalar norm has eigenvalue 1. Write \(D_\perp\) for spatial gradient on scalars.

For \(z^2=2e_d\), expansion gives
\[
 2\nabla^a Z(c)_{ab}
 =d c_b+\nabla_V c_b+(\nabla^a v_b)c_a
     +v_b\,\mathrm{div}\,c^\sharp-z^2\nabla_b(c(V)).
\]
In this expression \(\mathrm{div}\,c^\sharp=(Vu+d\cdot u)/z+\mathrm{div}\,w^\sharp\). Also \(\mathrm{div}\,w^\sharp\) is its spatial trace by geodesicity. The differential of \(u\) decomposes as \(-(Vu)v+D_\perp u\). It follows that the conjugate of this divergence operator is
\[
 LU=
 \binom{(2-z^2)Vu+2d\,u+z\,\mathrm{div}\,w^\sharp}
       {\mathcal D_V w+(dI+W)w+zD_\perp u},
 \qquad U=(u,w).
\]
For \(X_i=\mathcal D_iU\), put \(LU=A^i X_i+B_0U\), with
\[
 A(\xi)=
 \begin{pmatrix}(2-z^2)\xi(V)& z(P\xi)^*\\
                  zP\xi&\xi(V)I\end{pmatrix},\qquad
 B_0=\operatorname{diag}(2d,dI+W).
 \tag{D.S1}
\]
Symbols here are evaluated on real covectors. In the scalar case \(U=\ell\), \(\mathcal D\) is ordinary differentiation, \(A=V\), \(B_0=d\). From now on \(\mathcal D\) includes Levi-Civita differentiation on any spacetime indices. For the one-form symbol,
\[
 (\mathcal D_i A)(\xi)=
   \xi(W_i)\operatorname{diag}(2-z^2,I)
    +z\,\xi(V)\begin{pmatrix}0&W_i^*\\W_i&0\end{pmatrix}
\]
by differentiation of \(P\). The off-diagonal divergence vanishes since \(W_V=0\). Thus
\[
 (LU,U)=\tfrac12\mathrm{div}\,(A U,U)+(K_zU,U),\qquad
 K_z=B_0-\tfrac12\mathcal D_i A^i
   =\operatorname{diag}\big((1+z^2/2)d,\ dI/2+W\big).
 \tag{D.S2}
\]
For the scalar \(K_z=d/2\). These first-order formulas extend to \(z=0\), although the change of bundle variables there is singular.

On any slab \([t_1,t_2]\times X_{\rm slice}\) set
\[
 m=\exp(-N f+2q t_*),\quad h=d_{\rm ext}\log m=-N d_{\rm ext} f+2q\,dt_*,
 \qquad f=(r-r_0)^2-\cos\theta.
\]
We write \(df\) for the exterior derivative below. For an outward defining covector \(\nu\), take
\[
 n=\nu/|\nu|_V,\qquad |\xi|_V^2=\xi(V)^2+|P\xi|^2
\]
on real covectors. Use the boundary density \(dS_n=|\iota_Y d\mathrm{vol}_g|\) restricted to the face, for any \(Y\) with \(n(Y)=1\) and a local volume form. This gives flux \(n(J)dS_n\) for a vector \(J\). In particular no factor from Lorentzian unit normalization is missing. All bulk and face integrals below include \(m\) against the respective densities. Write them as \(\int\) and \(\int_\partial\) and put subscripts on faces when needed. The top and both radial exits are outgoing. The bottom has the opposite time conormal and is incoming. Corners give no additional term in Stokes' formula. Both horizons and the two axes lie inside the manifolds of integration.

By (D.S2) the integrated identity is
\[
 \int (LU,U)=\int\big((K_z+\tfrac N2 A(df)-qA(dt_*))U,U\big)
           +\tfrac12\int_\partial(A(n)U,U).
 \tag{D.S3}
\]

Here \(-q A(dt_*)\) comes from differentiating \(m\) in the divergence. We take \(|q|\le q_*\).

Here are explicit tests on the remaining principal forms. In a \(V\)-orthonormal frame put \(T=X_0\), \(Y=(X_1,X_2,X_3)\), \(D=A^0\), \(C_sY=\sum_{i=1}^3 A^i X_i\), and \(n=(a,b')\), where \(a=n(V)\). On each outgoing face \(a>|b'|\) by timelikeness and orientation, and \(a^2+|b'|^2=1\). For all \(0\le z\le1/4\),
\[
 A(n)\ \ge\ (a-z|b'|)I\ \ge\ 3a I/4 .
\]
For the leading flux define
\[
 E_n(X)=\tfrac12(A(n)X_i,X^i)-(n^i X_i,A^j X_j).
\]
At \(n=(1,0)\), this equals
\(\tfrac12(DT,T)+\tfrac12\sum_i(DX_i,X_i)+(T,C_sY)\)
where the sum is spatial. Its lower bound is \((1-\sqrt3 z)|X|^2/2\ge |X|^2/4\) in the positive \(V\)-frame norm. For \(n=(1,e_1)\), put \(J=T-X_1\). Expansion gives
\[
 E_n=\tfrac12((D-A^1)J,J)
       +\tfrac12\sum_{i=2}^3 ((D+A^1)X_i,X_i)
       +\sum_{i=2}^3(J,A^i X_i)\ \ge0,
\]
because \(D\pm A^1\ge(1-z)I\) and \(\sqrt2 z\le1-z\). Rotating the spatial frame and using linearity in \(n\) gives
\[
 E_n(X)\ge (a-|b'|)|X|^2/4 .
 \tag{D.S4}
\]
This handles exits even when the timelike conormal is close to null.

The last principal test is
\[
 G(X)+\tfrac32 |A^jX_j|^2\ \ge\ c_3 |X|^2,\qquad
 G(X)=(X_i,X^i),\qquad c_3=1/4 .
 \tag{D.S5}
\]
After subtracting \(c_3|X|^2\) the left side becomes
\(-5|T|^2/4+3|Y|^2/4+3|DT+C_sY|^2/2\).
Minimizing over \(Y\) gives the form on \(T\) with matrix
\[
 \tfrac32 D(I+2 C_s C_s^*)^{-1}D-\tfrac54 I.
\]
Indeed the minimizing \(Y\) is \(-2 C_s^*(I+2 C_s C_s^*)^{-1}DT\).
Here \(C_s C_s^*=\operatorname{diag}(3z^2,z^2 I)\). Both diagonal values of the matrix are at least \(1/12\) for \(0\le z\le1/4\), using \(D=\operatorname{diag}(2-z^2,I)\). For the scalar take \(D=1,\ C_s=0\) in these same tests.

## Lemma D.6. A uniform lower bound for all five components

For \(|q|\le q_*\) define \(p_1=200df-qdt_*\). The matrix in (D.S3) satisfies
\[
 K_z+A(p_1)\ \ge\ m_0 I,\qquad m_0=0.00272.
\]
At either exit and the top, \(A(n)\ge.4I\) and \(E_n(X)\ge12\cdot10^{-6}|X|^2\).

**Proof.** Multiply the bulk matrix by \(s^{-2}=U/A\le1\). On the south axis \(s=1\), and at \(q=q_*\) either polar diagonal is
\[
 B_-(x,a,\delta,y)
 =\tfrac12 J'+2\frac{rJ-a\sqrt{\Xi-E^2}}A+
       N(r-r_0)J-q_*\mathcal P .
 \tag{D6.1}
\]
The following strict bound is the only one requiring adaptive subdivision.
\[
 B_->0.002721 .
 \tag{D6.2}
\]
We give the covering argument including the treatment of the implicitly defined radius. Write
\[
 u=(r_0-1)/\delta,\quad \Phi(t)=
 \tfrac12(1+\delta t(1-t)L_1(1+\delta t)).
\]
By Lemma D.2 the true \(u\) belongs to \([0,1]\) and solves \(u=\Phi(u)\). Starting with this interval take twelve successive interval images under \(\Phi\). Each one still contains the true \(u\) for each parameter in the cell. The derivative of the solution is determined by
\[
 (1-\Phi'(u))\partial_i u=(\partial_i\Phi)(u),\qquad
 \Phi'(u)=\frac{\delta}{2}\big[(1-2u)L_1(r_0)+\delta u(1-u)L_1'(r_0)\big],
\]
where the derivative on the right of the first formula keeps the argument fixed and
\(L_1'=-1/(r-x)^2-1/(r+d_0)^2+2(r^2-a^2)/A^2\).
The sign \(1-\Phi'(u)>0\) is checked every time. The derivative bound uses this implicit equation independently of the number of images taken.

Introduce the regularized quantities
\[
 \bar E=\sqrt{u(1-u)K(r_0)/A_0},\quad
 \bar J=(y-u)\sqrt{T_r/A},\quad
 C=\frac{4-2\tau(1-2y)-\tau^2y(1-y)}{K},\quad
 \bar D=y(1-y)K .
\]
Then \(E=\delta\bar E,\ J=\delta\bar J,\ D=\delta^2\bar D,\ \mathcal C=AC/\delta^2\), and
\[
 \bar P=\delta\mathcal P=\frac{1+\bar J^2 A C}{\bar E-\beta\bar J},\qquad
 \bar Q=\delta\mathcal Q=\frac{\beta+\bar E\bar J A C}{\bar E-\beta\bar J}.
\]
The code evaluates (D6.1) with these substitutions and differentiates by the sum, product, quotient and square root rules. The four derivative slots have order \(x,a,\delta,y\). Every division excludes zero and the square roots used in differentiation have positive arguments.

Divide the \(\delta\) range into 20 equal closed intervals and the \(y\) range into 17. On every product with the **full** \(x,a\) intervals, the upper ends of \(\partial_x B_-,\partial_a B_-\) are negative. Their reported maxima are below \(-.319,-1.80\). Consequently the worst value occurs at \(x=.22,\ a=.21\). On the remaining two-dimensional boxes recompute both remaining derivatives with these \(x,a\). Where a derivative has strict sign throughout, choose the minimizing endpoint for that coordinate. Choose the midpoint otherwise. If \(w\) is this base point, the mean value formula along a straight segment in the box gives the lower bound
\[
 \inf B_-(w)+\sum_{\text{unsigned }i}
 \inf\big((I_i-w_i)\,\partial_i B_-(I)\big).
\]
Here \(\inf\) denotes the lower endpoint of the computed interval. All omitted terms are nonnegative by the endpoint choice. If the bound fails to separate from \(0.002721\), bisect the \(\delta\) variable, then \(y\), alternating recursively. Both halves must pass. Failure to close at depth 18 aborts the calculation. The evaluations at 192 and 384 bits each use 22 splits and 362 leaves, including all boundary points. The resulting lower bounds both exceed \(0.00272136\). This proves (D6.2).

To compare the other entries with (D6.1), put \(w=w_2/s^2\), \(h_1=ha^3\chi/(AG)\). Then
\[
 \frac{d}{s^2}=J'+2w-Sh_1,\qquad
 \frac{(W_{11},W_{22},W_{33})}{s^2}
   =(J'-t^2w,w,(1+t^2)w-Sh_1),
 \qquad
 \frac{W_{13}}{s^2}=\frac{st}{A}(a\chi J-rG).
\]
In particular \(w=(rJ+a\chi G)/A\ge(rJ-a\sqrt{\Xi-E^2})/A\).
Also \(Vf/s^2=2(r-r_0)J+aSG/A\), with nonnegative radial part, and \(0<Vt_*/s^2\le\mathcal P\).
Inserting these inequalities yields the following comparisons for the scaled matrix.

| Entry | Lower bound, or absolute upper bound where indicated | Certified comparison |
|---|---|---|
| time | \(d/s^2-2q_*\mathcal P\) | \(>.25\) |
| scalar | \(d/(2s^2)-q_*\mathcal P\) | \(>.10\) |
| radial | \(d/(2s^2)+W_{11}/s^2-q_*\mathcal P\) | \(>.70\) |
| either polar | \(B_-+S(200aG/A-a^2\lvert w\rvert/U-3\lvert h_1\rvert/2)\) | \(>.002721+30S\) |
| radial-polar, absolute | \(k\sqrt{s^2a^2/U}\,\lvert a\chi J-rG\rvert/A\) | \(\le .25k\) |
| time-spatial block, norm | \(z\lvert p_1\rvert_V\) | \(\le z(1+250k)\) |

For the last row put \(T=\delta t_*\) and use (D.G3)–(D.G6) to obtain
\[
 \begin{split}
 |p_1|_V &\le 400\delta^2|y-u|\,|dy|_V+q_*|dT|_V/\delta
                +200k\sqrt{2(aG/U)^2+\Theta/U},\\
 |dy|_V^2 &\le 2(s^2\bar J)^2+|\bar D/U|,\qquad
 |dT|_V^2\le 2(VT)^2,\qquad VT=s^2\bar P-t^2\delta^2\bar E/\Theta .
 \end{split}
\]
These comparisons use 32 equal \(y\) intervals, all three full parameter intervals and interval inputs \(\chi\in[-1,1]\), \(S,\chi^2\in[0,1]\) independently. The coefficient independent of \(k\) is below \(.134\) and that of \(k\) is below 211. The same calculation gives \(|d_{\rm ext}\log m|_V<421\) and \(|W|<1.054\) in the positive Hilbert–Schmidt norm using the sum of squares in (D.G7).

Let \(u_0,r_1,x_2,y_3\) now denote absolute values of the split components, \(M_1^2=r_1^2+x_2^2+y_3^2\). The radial-polar cross term costs at most
\(.5 k r_1y_3\le .25(r_1^2+k^2y_3^2)\).
The time-spatial term costs
\[
 2z(1+250k)u_0M_1
 \le .2u_0^2+10z^2(1+250^2 k^2)M_1^2.
\]
Since \(.002721-10z^2>.00272\) and \(30-.25-10z^2\,250^2>0\), this proves the required bound on both polar components. On the radial component use \(.70-.25-10z^2(1+250^2)>.00272\), and on the time component use \(.25-.20>.00272\). The scalar entry already suffices. These estimates extend across both poles by continuity of the quadratic form.

For any of \(\nu=dT,-dy,dy\) on the corresponding outgoing face, \(n=\nu/|\nu|_V=(a_n,b')\) satisfies
\[
 a_n-|b'|=\frac{-g^{-1}(\nu,\nu)}{|\nu|_V^2(a_n+|b'|)}
 \ge \frac{-g^{-1}(\nu,\nu)}{2|\nu|_V^2}.
\]
The two numerators for time and radial conormals are
\((A^2 C-\delta^2 a^2 S/\Theta)/U\) and \(-\bar D/U\).
The preceding bounds for the denominators on the time slices, and the same bounds evaluated at the two exact exit values of \(y\), give a uniform lower bound greater than .0069. The orientation check on the exits is \(\pm\bar J>0\) with the outward sign. The estimates for \(A(n)\) and (D.S4) imply the claimed weaker bounds on both outgoing forms. This proves Lemma D.6.

For perspective, at \((x,a,\delta,y)=(.22,.21,.01,.1634)\) the south-axis polar entry is \(0.00272652537\ldots\). Thus the minimum of the five-component form is between .00272 and .002727. With \(N=120,\ q=z=2^{-24}\), the corresponding entry at \((.22,.21,.01744,-.01)\) is \(1.09785391\ldots\,10^{-6}\). The new certified lower bound is over 2477 times this old witness. The factor 2500 is approximate. At the new witness, doubling \(q_*\) or reversing the sign of \(N\) makes that entry negative. Taking \(N=120\) with the new time weight fails at \(y=-.01\) for the same \(x,a,\delta\).

## Lemma D.7. Bounds for the curvature and the derivative of the deformation

In the positive \(V\)-frame Hilbert–Schmidt norms we have
\[
 |\mathrm{Rm}|<175,\qquad |\nabla W|<332,\qquad |F|<10 .
\]
Here \(W=\nabla V\) with all spacetime components included.

**Proof.** Use \(T=\delta t_*\), \(y\) and the rotating sphere variable \(\phi_*\). Write \(\gamma\) for the unit round metric, \(\ell_\phi=S\,d\phi_*\), and \(Z_\phi=\partial_{\phi_*}\). Define
\[
 B_r^*=\frac{a(r+r_0)(y-u)}{A_0},\quad
 \alpha=1-\frac{a^2 S}{A_0},\quad
 L=\alpha\,dT-\frac{\delta a}{\Xi}\ell_\phi,\quad
 Z=A\partial_T-\Xi B_r^* Z_\phi,\quad \zeta=\Xi-a\omega S .
\]
Thus \(L=\delta\lambda_1\) and \(\lambda_2=A\,d\phi_*/\Xi+B_r^*dT\). With the above barred variables, (D.G2) becomes
\[
\begin{aligned}
 g={}&-\bar D L^2/U+2\beta L\,dy+UC\,dy^2+U\gamma/\Theta\\
 &+\frac{a^2(\Xi-hA)(\Theta A+\Xi U)}{U\Theta\Xi^2}\ell_\phi^2
 +\frac{2\Theta A B_r^*}{U\Xi}\ell_\phi\,dT
 +\frac{\Theta S (B_r^*)^2}{U}dT^2 .
\end{aligned}
\]
The dual formula is
\[
\begin{aligned}
 U g^{-1}={}&-C Z^2+2\beta Z\partial_y+\bar D\partial_y^2+\Theta\gamma^{-1}\\
 &+\frac{(ha^2-a\omega)(\zeta+\Theta)}{\Theta}Z_\phi^2
   +\frac{2\zeta\delta a}{\Theta}Z_\phi\partial_T+
   \frac{\delta^2 a^2S}{\Theta}\partial_T^2 .
\end{aligned}
\]
Indeed \(\Theta A-\Xi U=a^2 S(\Xi-hA)\) removes the apparent pole in the metric, and \(\zeta-\Theta=(ha^2-a\omega)S\) removes it in the cometric. Direct inversion first on \(S>0\) gives the radial block in the pair \(Z,\partial_y\), and the angular square \((\zeta Z_\phi+\delta a S\partial_T)^2/(\Theta S)\) together with \(\Theta\partial_\theta^2\). Combining the latter terms gives the expression above. In these coordinates
\[
 v=-\bar E\,dT+\bar Q\,dy-aG\,d\chi/\Theta .
\]

By rotational symmetry put the evaluation point at \((k,0,c)\) on the sphere, where \(c=\cos\theta\). With local coordinates \(\xi,\upsilon\), use the embedding
\[
 (X,Y,\chi)=(k,0,c)\sqrt{1-\xi^2-\upsilon^2}
                    +(c,0,-k)\xi+(0,1,0)\upsilon .
\]
Thus \(\ell_\phi=X\,dY-Y\,dX\), and at the origin \(Z_\phi=k\partial_\upsilon\), \(\gamma^{-1}=I\). The quadratic Taylor polynomial of the square root is \(1-(\xi^2+\upsilon^2)/2\) and its cubic part vanishes. It follows that this truncation also gives the correct two-jets of \(dX,dY,d\chi\) after differentiation. The round metric has angular components \(\delta_{ij}+w_iw_j\) through degree two, \(w=(\xi,\upsilon)\), since the exact second term is \(w_iw_j/(1-|w|^2)\). The coordinate components of \(V\) at the origin in order \(T,y,\xi,\upsilon\) are
\[
 \frac1U\left(
 A\bar P-\delta^2a^2 S\bar E/\Theta,\quad A\bar J,\quad
 akG,\quad k\Xi[-B_r^*\bar P-\delta a\alpha\bar E/\Theta]\right).
\]
These follow by transforming (D.G5). No interval expression divides by \(k\).

The code evaluates ordinary two-jets in these coordinates. For a product \(f=ab\) use
\(f_{ij}=a_{ij}b+a_i b_j+a_j b_i+ab_{ij}\).
To divide solve the same equation for the unknown derivatives of the first factor, first at order one, then order two. For a square root \(b^2=a\) the Hessian is \((a_{ij}-2b_i b_j)/(2b)\). The parameters and \(u\) are constant under all these derivatives. To state the tensor contractions, write
\[
 b_{mij}=(g_{mj,i}+g_{mi,j}-g_{ij,m})/2,\quad
 \Gamma^l_{ij}=g^{lm}b_{mij},\quad
 W_{ij}=v_{j,i}-V^m b_{mij}.
\]
Then
\[
 \begin{aligned}
 \partial_t V^m&=g^{mn}W_{tn}-\Gamma^m_{tn}V^n,\\
 (\nabla_t W)_{ij}
 &= v_{j,it}-(\partial_t V^m)b_{mij}-V^m\partial_t b_{mij}
          -\Gamma^m_{ti}W_{mj}-\Gamma^m_{tj}W_{im},\\
 R_{ijlt}&=\partial_l b_{itj}-\partial_t b_{ilj}
             -\Gamma^m_{il}b_{mtj}+\Gamma^m_{it}b_{mlj}.
 \end{aligned}
\]
Here \(t\) ranges over all four indices. The last identity follows by inserting \(b_{itj}=g_{im}\Gamma^m_{tj}\) and \(\partial_l g_{im}=b_{ilm}+b_{mli}\) into the curvature commutator. For \(F\) each scalar coefficient in Lemma D.2 is at most \(1/U\) in magnitude, by \(C_r^2+B_r^2=1/U^2\) and \(Q^2+P_m^2<1\). Its two exterior products are \(dy\wedge L\) and \(-A\,d\xi\wedge d\upsilon/\Xi+B_r^* d\chi\wedge dT\) at the chart center, since \((c,0,-k)\times(0,1,0)=(k,0,c)\).

For a coordinate covector \(dx^i\) its norm in the positive cometric is \(B_i=\sqrt{g^{ii}+2(V^i)^2}\), with no sum. The Hilbert–Schmidt norm of a tensor product of coordinate covectors equals the product of these norms. The triangle inequality therefore bounds the norm of any covariant tensor by
\[
 \sum_{i_1,\ldots,i_j}|T_{i_1\ldots i_j}| B_{i_1}\cdots B_{i_j}.
\]
For curvature one may sum just over the two ordered antisymmetric pairs and multiply by four. Raising an index in an orthonormal Lorentz frame preserves the positive component norm. This explains the exact norm conversion in the implementation.

The cover for these expressions has 32 equal \(y\) intervals and eight equal \(c\) intervals with the full other three ranges. At the polar endpoints use the nonnegative lower endpoint zero for \(k\) when the lower interval bound on \(1-c^2\) is nonpositive. Otherwise use its lower square root. In each cell every formula is bounded before taking the maximum over cells. The resulting upper bounds at both precisions are less than 174.33, 331.48 and 9.42 respectively. The wider bounds in the lemma follow. No previously tabulated size of a metric component, Christoffel symbol or curvature component enters these computations.

## Lemma D.8. The two identities for the wave and bounds for their lower terms

Only now fix lower-order bounds. For the diagonal equation write \(\mathcal P=P_0+\lambda L\), using \(\mu=\lambda\) for scalars. On one-forms
\[
 S^{-1}\nabla_i S=\mathcal D_i+G_i,\qquad
 G_i=\begin{pmatrix}0&z W_i^*\\ W_i/z&0\end{pmatrix}.
\]
Indeed \(\nabla_i w=\mathcal D_i w+w(W_i)v\). Hence for the conjugate of \(-\Box-\mathrm{Ric}^\sharp\),
\[
 P_0U=-\mathcal D^iX_i+B^i X_i+C_0U,\quad
 B^i=-2G^i,\quad
 C_0=-\mathcal D^iG_i-G^iG_i-S^{-1}\mathrm{Ric}^\sharp S .
 \tag{D.S6}
\]
With \(R_{ij}=[\nabla_i,\nabla_j]\) on covectors in coordinates, the split curvature is zero on the scalar slot, and on the spatial slot is
\[
 \mathcal R_{ij}=P R_{ij}|_{V^\perp}-W_i W_j^*+W_j W_i^* .
 \tag{D.S7}
\]
This follows from the spatial diagonal block of the commutator of \(\mathcal D+G\). For the separate scalar equation \(B=C_0=\mathcal R=0\).

Put \(H=h^iX_i+B^i X_i+C_0U\). The first integration by parts gives
\[
 \int(P_0U,U)=\int [G(X)+(H,U)]-\int_\partial(n^i X_i,U).
 \tag{D.S8}
\]
The second identity is
\[
 \begin{aligned}
 \int(P_0U,LU)&=\int I_2+\int_\partial [E_n(X)-(n^i X_i,B_0U)],\\
 I_2&=(H,LU)
   +(X^i,(\mathcal D_i A^j)X_j+A^j\mathcal R_{ij}U
                 +(\mathcal D_i B_0)U+B_0 X_i)\\
 &\hspace{1em}-\tfrac12(X^i,(\mathcal D_j A^j+h_j A^j)X_i).
 \end{aligned}
 \tag{D.S9}
\]
In fact the first integration gives the term \((X^i,\mathcal D_i(LU))\) and face term \(-(n^iX_i,LU)\). The Hessian obeys \(\mathcal D_i X_j=\mathcal D_j X_i+\mathcal R_{ij}U\) by torsion freeness. Hermiticity then turns \((X^i,A^j\mathcal D_j X_i)\) into half a divergence minus half the derivative of \(A\). Integrating that divergence contributes the positive half of the face form and the negative half with \(h\) in (D.S9). All commuted derivatives are accounted for in these identities.

Take \(x=|X|\), \(y=|U|\) in just the energy estimates. We claim the pointwise bounds
\[
 |LU|\le3x+8y,\qquad
 |H|\le3\cdot10^5 x+10^{12}y,\qquad
 |I_2|\le10^6 x^2+4\cdot10^{12}xy+10^{13}y^2.
 \tag{D8.1}
\]
To see this, write \(W_0,W_1,R_0,H_w\) for the computed norm bounds on \(W,\nabla W,\mathrm{Rm},h\) respectively. When contracting against \(g\) use the Hilbert–Schmidt norm \(2\) of its orthonormal-frame matrix. Spatial projection has norm one. The following numbers bound \(|A|,|\mathcal D A|,\|B_0\|_{\rm op}\) and \(\sup_{|U|=1}|(\mathcal D B_0)U|\) in that order.
\[
 a_0=\sqrt{7+6z^2},\qquad a_1=W_0\sqrt{7+2z^2},\qquad
 b_0=4W_0,\qquad b_1=4W_1 .
\]
Indeed the derivative symbol in Lemma D.5 has diagonal and off-diagonal terms with disjoint supports in the matrix indices. The diagonal block has squared norm at most 7 and the two off-diagonal entries cost \(2z^2\) for each row vector \(W_i\). Also \(d\) and its differential have bounds \(2W_0,2W_1\) by trace contraction. The spatial block of \(\mathcal D W\) acting on spatial inputs is obtained by projecting \(\nabla W\), since \(W_V=0\) and its output is spatial. These facts give the stated bounds for \(B_0\) and its derivative.

Write \(g_z=(z^2+z^{-2})^{1/2}\). The connection term in (D.S6) and its derivative have norms bounded by \(g_z W_0,g_z W_1\). Contraction \(\sum_i\pm G_iG_i\) costs at most \(\sum_i |G_i|^2\). The Ricci endomorphism costs \(2R_0\) before conjugation, and conjugation costs at most \(1/z\) in the positive norms. Thus
\[
 |H|\le H_1 x+H_0 y,\quad
 H_1=H_w+2g_z W_0,\quad
 H_0=2g_z W_1+g_z^2 W_0^2+2R_0/z .
\]
By (D.S7) the curvature term has norm at most \(R_0+2W_0^2\). The symbol divergence costs \(2a_1\) before the factor \(1/2\) in (D.S9). Cauchy–Schwarz in every remaining contraction of (D.S9) now gives
\[
 \begin{aligned}
 |I_2|&\le (a_0 H_1+2a_1+b_0+H_w a_0/2)x^2\\
 &\quad +(b_0 H_1+a_0 H_0+a_0(R_0+2W_0^2)+b_1)xy+b_0 H_0y^2 .
 \end{aligned}
\]
Substitution of the computed bounds gives (D8.1). For example \(H_1<139000,\ H_0<4.84\cdot10^9\) before rounding. The large factor \(z^{-1}\) only enters the lower-order coefficients of the wave after the positive principal tests. This proves Lemma D.8.

## Lemma D.9. Absorption, incoming data and triangular forcing

Keep \(\eta=10^{-8}\) for the multiplier in this lemma, unrelated to the angular one-form in (D.G2). Take \(\lambda=\mu=10^{16}\). For a diagonal equation write \(\mathcal P=P_0+\lambda L\) as in Lemma D.8. Pair it against \(U+\eta LU\). By (D.S3) and Lemma D.6 the first-order terms contribute at least
\[
 \lambda m_0 y^2+\lambda\eta|LU|^2 \quad\text{in the bulk},\qquad
 .2\lambda y^2 \quad\text{on outgoing faces}.
\]
Since \(\lambda\eta>3\), use \(3|LU|^2\) with (D.S5), and
\(|A^jX_j+B_0U|^2\ge |A^jX_j|^2/2-|B_0U|^2\).
Consequently \(G(X)+3|LU|^2\ge x^2/4-192 y^2\).
Combining this with (D.S8), (D.S9) and (D8.1) yields the following coefficients of \(b_x x^2+b_y y^2-b_{xy}xy\) in a lower bound.

| region | \(b_x\) | \(b_y\) | \(b_{xy}\) |
|---|---|---|---|
| bulk | \(1/4-\eta10^6\) | \(\lambda m_0-10^{12}-\eta10^{13}-192\) | \(3\cdot10^5+4\eta10^{12}\) |
| outgoing | \(12\cdot10^{-6}\eta\) | \(.2\lambda\) | \(1+8\eta\) |

Indeed \(|n^i X_i|\le x\), so the two boundary cross terms have costs \(xy,\eta b_0 xy\). For each row \(b_x/2>5\cdot10^{-14}\), \(b_y-b_{xy}^2/(2b_x)>1\) by direct arithmetic. Completing the square therefore gives the lower bound \(\Delta(x^2+y^2)\), where \(\Delta=5\cdot10^{-14}\). The numerical slack permits perturbations of the bounds on the displayed terms, without changing the operator.

The bottom term is bounded in absolute value by \(\beta_0(x^2+y^2)\) with \(\beta_0=1+9\eta+3\lambda/2\). In fact (D.S8) costs at most \(xy\). The boundary term in (D.S9) costs at most \((3/2+3)x^2+8xy\) before multiplication by \(\eta\), and (D.S3) costs at most \(3y^2/2\) before multiplication by \(\lambda\). This estimate retains the field and the entire derivative trace. The latter is determined by the tangential derivatives of the first Cauchy datum and the second Cauchy datum.

Put
\[
 \mathcal E(U)=\left(\int+\int_{\rm out}\right)(x^2+y^2),\qquad
 \mathcal I(U)=\int_{\rm in}(x^2+y^2).
\]
The integrals still contain the weight \(m\). Since \(|U+\eta LU|\le(1+11\eta)(x^2+y^2)^{1/2}\), Young's inequality costs at most \(\Delta(x^2+y^2)/2\) in the bulk plus \((1+11\eta)^2|\mathcal P U|^2/(2\Delta)\). Both \(2\beta_0/\Delta\) and \((1+11\eta)^2/\Delta^2\) are less than \(R_*=10^{30}\). Hence
\[
 \mathcal E(U)\le R_*\left(\mathcal I(U)+\int |\mathcal P U|^2\right).
 \tag{D9.1}
\]
The smooth invertible stationary map \(S\) gives uniform equivalence with the original field and first derivative norms by (D.S6) and its connection formula.

For \(BD(c,\ell)=(G_1,G_2)\), apply (D9.1) first to \(\ell\). The equation for \(U=S^{-1}c\) has source \(S^{-1}G_1-S^{-1}4F_b{}^a(\nabla_a\ell-\mu v_a\ell)\). The second summand has norm at most \(40(|d_{\rm ext}\ell|+\mu|\ell|)\), because \(|v|_V=1\) and Lemma D.7 bounds \(F\). Squaring and using (D9.1) twice gives
\[
 \mathcal E(U)+\mathcal E(\ell)
 \le 10^{96}
 \left(\mathcal I(U)+\mathcal I(\ell)+
     \int (|S^{-1}G_1|^2+|G_2|^2)\right).
 \tag{D9.2}
\]
Indeed \(2R_*+3200(1+\mu^2)R_*^2<10^{96}\). No coefficient in the proof depends on slab length or charge direction.

## Proof of Theorem D and its application

The time equation implies \(e^{i\sigma t_*}(c,\ell)\) is a polynomial of degree at most \(k-1\) with smooth spatial coefficients, by taking \(k\) ordinary derivatives in stationary coordinates. If initially defined on a future interval, its polynomial extension obeys the same stationary differential equation on the whole line since the exponential times polynomial residual vanishes on an interval. Stationary bundle maps and the first derivatives in (D9.2) preserve this degree bound after the exponential is removed.

Set \(q=q_*>0\) and take \([-T_0,0]\) with \(T_0\ge1\). On the bottom slice the squared mode factor is \(e^{-2\Im\sigma\, T_0}\). Including \(m\) gives
\[
 \mathcal I(U)+\mathcal I(\ell)
 \le C_{\rm mode}(1+T_0)^{2(k-1)}\exp(-2(q_*+\Im\sigma)T_0).
\]
The fixed spatial density and \(e^{-Nf}\) are bounded on the extended slice. For \(q_*+\Im\sigma>0\), the right side tends to zero by the exponential series, using any power strictly above \(2(k-1)\). With zero forcing, (D9.2) forces the nonnegative integral over every fixed past subslab to vanish. The weight is strictly positive there. Smoothness gives zero pointwise up to all faces, and the polynomial identity gives zero for every time. This proves the theorem.

For a smooth generalized wave state \(h\) in this strip satisfying \(Ph=0\), Lemma D.1 gives \(BDCh=0\) and stationarity preserves the time equation under \(C\). Hence \(Ch=0,\ Eh=0\). This applies to every vector in a smooth generalized chain. It does not by itself establish smoothness of the Laurent ranges, a gap for the gauge-fixed wave operator, or mode exclusion for the ungauged Einstein–Maxwell equations. In reference time \(L_0 t=L t_*\) the corresponding strip is \(\Im\sigma_t>-(L_0/L)2^{-16}\), so \(\Im\sigma_t>-2^{-17}\) suffices uniformly for a reference length from the same block.

If the same stationary equation and a smooth mode are given on a smaller positive collar, it suffices to extend through a closed annulus strictly beyond each horizon. Indeed \(dr\) is timelike there. Insert the time polynomial in the equation to obtain a finite system on the coefficient vector, replacing time differentiation by a constant matrix. The principal part in \((r,\theta,\phi_*)\) is scalar on this enlarged bundle and the restriction of the Lorentzian cometric to the spatial covectors. It contains the timelike covector \(dr\). Its quotient after completing the radial square is positive definite because the orthogonal complement of a timelike covector is positive definite. The ordinary finite-time smooth Cauchy theorem for normally hyperbolic systems on a compact spacelike cylinder extends the coefficients from an interior cut to the full exit, with agreement by uniqueness on the overlap. This uses a cut at positive distance from the characteristic horizon. The full-slice conclusion now applies with the same rates.

## Reproduction and tests for this chapter

Use `python3 -B verify.py` from the extracted directory. The instructions in [README.md](README.md) specify dependencies and the optional instrumented build.

The C++ driver uses only integers and outward-rounded real balls, with the input decimal endpoints supplied as rational numbers. The 192- and 384-bit runs use the same formulas. Enclosure widths may vary since Arb also uses fixed-precision error radii. Every strict comparison must still pass before the success line is printed. The test at twenty exact parameter and slice points, including both poles and both horizons, checks the metric inverse, normalization, geodesic condition and trace and squared norm of (D.G7) against the coordinate derivatives. These interval consistency checks supplement the algebraic proof.

The independent symbolic checks differentiate the boosted coframe and verify the scaled angular remainder, quotient and rotation identities, with 149 scalar equalities and 15 detected mutations. The local stress tests prescribe normal-coordinate curvature jets and arbitrary derivatives of a unitary connection. They test (D.G1), (D.S8) and (D.S9) by direct differentiation at \(z=1/4,2^{-16}\), with 176 exact comparisons and 11 detected mutation types. The C++ tests also check the adverse south-axis changes in Lemma D.6 and verify that reducing the rate by a factor 1000 breaks the chosen outgoing Young bound. That last failure concerns a sufficient estimate only.

The same breaker command also runs damping/south.py. This second check of (D6.2) uses only Python integers. Endpoints are multiples of \(10^{-42}\), with floor division for lower ends and negated floor division of negated numerators for upper ends. For square roots of positive scaled endpoints \(b\), use integer square roots of \(10^{42}b\) rounded down and of \(10^{42}b-1\) rounded down plus one, respectively. All inputs and all split points are exact at this scale. The solver intersects sixteen images in the offset \(w=u-1/2\), using
\(2w=\delta(1/4-w^2)L_1(1+\delta(1/2+w))\).
Implicit differentiation uses the derivative of the residual in this variable. The angular-independent chart factor is evaluated as
\((2-\tau(1-y))(2+\tau y)\).
The initial \(10\times12\) grid has widths .002 and .085, with bisection starting in \(y\). It yields 160 leaves and \(B_->.002725\). The coarser certified value in Lemma D.6 suffices for all subsequent calculations.

Five additional source mutations were compiled individually in temporary directories with Clang and run against FLINT. Each returned status 1. Changing \(N\) to 120, changing the denominator of \(z\) to 32768, or raising the south-axis certificate threshold from .002721 to .002727 exhausted the refinement budget. Lowering \(\lambda\) to \(10^{13}\) failed the bulk field test. Flipping the azimuthal sign in the radial vector \(Z\) of the inverse metric failed the direct matrix-inverse consistency check. Exhausted refinement alone says nothing about an inequality's truth. The adverse values at specific points are separately enclosed above.

# Full transport and the two growth tests

The object estimated here is the **fourteen-component wave system** of the gauge and data construction (1)–(9). We compute the transport in a moving null frame, retaining all entries through the final norm estimate. The two places requiring a sign are the trapped set and the conormal bundles of the two future horizons. The normalization of the null vector differs at these two places.

## Lemma T1. Units, gauge and first derivatives

Use signature \((-+++)\), \(D_x=-i\partial_x\), \(\Box=\nabla^a\nabla_a\), and symmetrization of weight \(1/2\). Write \(G=g^{-1}(\xi,\xi)\) for the quadratic symbol and \(\mathsf T h=h-\tfrac12g\,\mathrm{tr}_g h\) for trace reversal. We use \(\mathsf T^2=1\) in dimension four. Let \(h,A\) denote a metric variation and a globally defined potential variation. The magnetic class is fixed in the wave unknown. For physical radius \(L=r_+\), the background field has numerators \((Q,P_{\rm mag})=\Xi(e,m)\) and is \(F=m\Omega+dA_p\) with the regular \(A_p\) of (3). Neither the monopole term nor the part of \(F\) due to the angular velocity is dropped. All the identities below allow **arbitrary real** \(F\) at a point, including every charge angle.

Calculations of rates use each member's \(t_*=T/L\) and dimensionless radii. Indeed pullback sends the physical \(g,F\) to \(L^2g_{\rm ev},LF_{\rm ev}\), with inputs \((L^2 h,L A)\), \(V_{\rm phys}=L^{-1} V\) and damping rates \((\lambda,\mu)/L\). The Levi-Civita connection is unchanged under a constant rescaling. Thus the gauge covector and scalar scale as \(1,L^{-1}\), and the output rows as \(1,L^{-1}\). This is a constant invertible row and unknown change. At fixed \(\Lambda>0\), \(L=(\Lambda W/3)^{-1/2}\) with \(3.50<W\le3.63\). For the reference time \(t=T/L_0\) the event frequency is \(\sigma_{\rm ev}=(L/L_0)\sigma_t\). In transferring a strip one can divide its event depth by \(\max(1,\sup L/L_0)\). For instance \(L/L_0\) lies between \(1/2\) and \(2\) if both centers are in the block. The semiclassical parameters likewise differ by a bounded positive factor. These changes and their inverses are uniformly bounded on the fixed spatial product at each fixed order.

The ungauged rows are the variations of \(2\mathcal R,-J\) for
\[
 \mathcal R_{ab}=\operatorname{Ric}_{ab}-\Lambda g_{ab}
   -2(F_{ac}F_b{}^c-\tfrac14g_{ab}F_{cd}F^{cd}),\qquad
 J_b=\nabla^a F_{ab}.
\]
The stationary gauge differentials are \((\operatorname{div}\mathsf T h,\operatorname{div} A)\). In the Lorenz gauge the derivative acts on the difference of the two potentials, which vanishes at the background. There is no derivative of \(h\) in this gauge. The variation of the insertion acting on the background gauge violation vanishes as well. With \(v_D=V^\flat\) and \(Z(C)=v_D\odot C-e_dg\,C(V)\), the actual insertion is
\[
 (-2\nabla_{(a} C_{b)}+2\lambda\mathsf T Z(C)_{ab},
       -d\ell+\mu v_D\,\ell).
\]
Here \(0<e_d<1/2\), \(\lambda,\mu\ge2\) are the fixed finite event choices (the subsidiary argument may require a large choice), and \(V\) is the future unit field of Lemma T5 below. We use only its regularity, timelike sign and horizon contraction. The local rational identities in T1–T3 and the strict inequalities in T4–T5 are tested by analysis/wave.cpp. The companion program analysis/check.py checks the interval operands independently as fractions, including negative controls on enclosure coverage. These computations address local algebra and numerical inequalities.

Put \(k=\xi^\sharp\) and denote the derivative symbols **without** the factor \(i\) by
\[
 C=(\mathsf T h)(k,\cdot),\qquad \ell=A(k),\qquad
 v=\iota_k F,\qquad z_b=F_{bc}A^c .
\]
Dots in tensor identities denote bilinear contractions. From the variation
\(\gamma^d_{ab}=\tfrac12(\nabla_a h_b{}^d+\nabla_b h_a{}^d-\nabla^d h_{ab})\),
the two derivative terms of \(2\operatorname{Ric}'\) give
\(-\Box h+2\nabla_{(a}(\operatorname{div}\mathsf T h)_{b)}\) modulo curvature times \(h\). Likewise \(\nabla^a(dA)_{ab}=\Box A_b-\nabla_b\operatorname{div}A\) modulo curvature. Both mixed second derivatives cancel against the insertion, using the row signs \(2\mathcal R',-J'\). To get the remaining first derivatives, vary the stress at fixed metric with \(f=\xi\wedge A\). This gives
\[
 \begin{split}
 S_{ab}&=f_{ac}F_b{}^c+F_{ac} f_b{}^c-\tfrac12g_{ab}F^{cd} f_{cd}\\
       &=2(\xi\odot z+v\odot A)_{ab}-g_{ab}\,v\cdot A .
 \end{split}
\]
In the current, varying the inverse metric on the divergence gives a zeroth order term. Both varying connections contribute at first order. With \(\gamma(\xi)\) given by replacing \(\nabla\) by \(\xi\),
\[
 -g^{ac}\gamma^d_{ca}(\xi)F_{db}=-C^dF_{db},\qquad
 -g^{ac}\gamma^d_{cb}(\xi)F_{ad}=-h_{bd}v^d .
\]
In the second contraction the \(\xi_b h_{cd}\) term annihilates the skew form and the other two halves agree.

Consequently \(P=-\Box I+\mathcal B^a\nabla_a+\mathcal V_0\) in the induced tensor connections, where \(\mathcal V_0\) has order zero, \(\sigma_2(P)=G I_{14}\), and the **entire** covariant first order symbol is
\[
 \mathcal B(\xi)(h,A)=
 \left(-4S+2\lambda\mathsf T Z(C),\quad
    C^dF_{db}+h_{bd}v^d+\mu (v_D)_b\,\ell\right).                 \tag{T1}
\]
In a frame with connection matrix \(\Gamma\), the ordinary half-density subprincipal symbol is \(i\mathcal B(\xi)-2i\Gamma(k)\). Indeed the scalar divergence part of \(-\Box\), after conjugation by the square root of the metric density, gives \(-i\partial_a g^{ab}\xi_b\) at order one. It cancels with the half-density symbol correction \(+\tfrac i2\partial_x\cdot\partial_\xi G\). This also computes the spatial symbol after freezing the time covariable since the missing \(t_*\) derivative of the coefficients is zero. In particular frame derivatives survive coordinate changes, including the change to regular stationary time and azimuth.

## Lemma T2. A moving null frame with two normalizations

Along the cone let \(\mathscr D\) be the pulled back connection along \(H_G/(H_Gt_*)\), oriented by **increasing** \(t_*\), and let a prime denote ordinary differentiation in this parameter. Removing scalar spreading by the half-density calculation, the subprincipal operator is \(-i\nabla_{H_G}+i\mathcal B(\xi)\). Set \(q=k^\flat,\ b=dt_*(k)\ne0\). We may rescale \(k\) by a nonzero real factor along the ray since the quotient \(\mathcal B(q)/(2b)\) is unchanged. With \(q\) in place of \(\xi\) in (T1), the transport is
\[
 \mathscr D(h,A)=(T_h,T_A)=\mathcal B(q)(h,A)/(2b).                \tag{T2}
\]
Take \(\mathscr D k=\kappa k\). At trapping \(k=\xi^\sharp/|\xi(\partial_{t_*})|\) with the original spacetime covector \(\xi\). It is parallel because the denominator is conserved, so \(\kappa=0\). At a horizon conormal take \(k\) to be the future Killing generator with \(b=1\), where \(\kappa\) is its surface gravity. This second choice works for either sign of the original covector. There is no division by the vanishing stationary frequency there.

Two useful consistency identities on the cone are \(\mathrm{tr}\,S=0,\ S(k,\cdot)=\ell v\), since \(z(k)=v\cdot A\) and \(v(k)=0\). Differentiating the gauge symbols in (T2) gives, with \(d=g(V,k)\),
\[
 \mathscr D C=\kappa C-2v\ell/b+
       \frac{\lambda}{2b}(d C+v_D C(k)-2e_d q\,C(V)),
 \qquad
 \ell'=(\kappa+\mu d/(2b))\ell .                                \tag{T3}
\]
For the last identity both terms \(-C\cdot v+h(k,v^\sharp)\) are essential to obtain zero. These equations show why a scalar damping calculation alone would miss a test of the off-diagonal signs.

For a direct decomposition of the **whole** generator, take
\[
 N=-V/d-k/(2d^2),\quad n=N^\flat,\quad
 a_V=-1/(2d),\qquad v_D=a_V q-d n .
\]
Then \(g(k,N)=-1,\ N^2=0\). The screen is the Euclidean two-plane orthogonal to \(k,N\), representing \(k^\perp/\mathbb R k\). Use an orthonormal screen frame parallel for the projected connection along the ray, identifying screen vectors and covectors. There is a screen vector \(U\) such that
\[
 \mathscr D N=-\kappa N+U,\qquad \mathscr D e_A=U_A k .
\]
These formulas follow by differentiating the null pairings and the orthonormality conditions. In fact \(U=-(\mathscr D V)_{\rm screen}/d\). They account for the variation of the chosen complementary null direction.

Write \(I_S\) for the screen metric extended by zero on the two null vectors, \(H\) for a trace-free symmetric screen tensor and \(Y,W,B,w\) for screen covectors. The letters \(B,W\) are local to the decomposition.
\[
 \begin{aligned}
 v &=v_0 q+w,\qquad v_0=-F(k,N),\\
 C &=c q+W+j n,\qquad s_V=C(V)=dc-a_Vj,\\
 A &=\phi q+B-\ell n,\\
 h &=2y_0 q^2+2q\odot Y+2y_n q\odot n+
                   H-c I_S-2n\odot W-j n^2 .
 \end{aligned}                                                    \tag{T4}
\]
For example \(h(N,N)=2y_0,\ h(N,e)=-Y(e),\ h(N,k)=y_n,\ h(k,e)=W(e),\ h(k,k)=-j\). Trace reversal and contraction recover the stated \(C\). Hence these variables parametrize every amplitude uniquely. The constraint lift in the last two lines is equivalently \((\mathsf T[-2n\odot C-C(k)n^2],-\ell n)\).

Here are the component equations. Evaluate covectors on a screen frame element \(e\), write \(F(W,e)=F(W^\sharp,e)\) and use \({\rm tf}\) for the trace-free screen part. All first derivatives of these components include differentiation of their basis.
\[
 \begin{aligned}
 \phi'&=-\kappa\phi-B\cdot U+
    (c v_0-F(W,N)-v_0 y_n+Y\cdot w+\mu a_V\ell)/(2b),\\
 y_0'&=-2\kappa y_0-Y\cdot U+
                  (2F(N,B)+\lambda a_V c/2)/b,\\
 Y'(e)&=-\kappa Y(e)-H(U,e)+(c-y_n)U(e)\\
    &\hspace{9mm}+
   (-2F(e,B)+2\ell F(e,N)-2v_0 B(e)+\lambda a_V W(e)/2)/b,\\
 y_n'&= W\cdot U+(2\ell v_0-\lambda e_d s_V)/b,\\[2pt]
 H'&=-4(w\odot B)^{\rm tf}/b+2(U\odot W)^{\rm tf},\\
 B'(e)&=\ell U(e)+(F(W,e)+j F(N,e)+v_0W(e)+H(e,w))/(2b),\\[2pt]
 c'&=-W\cdot U+\lambda(1-2e_d)s_V/(2b)-2v_0\ell/b,\\
 W'&=(\kappa+\lambda d/(2b))W-jU-2w\ell/b,\\
 j'&=(2\kappa+\lambda d/b)j,\qquad
 \ell'=(\kappa+\mu d/(2b))\ell .
 \end{aligned}                                                    \tag{T5}
\]
To verify, in the vector frame \((k,N,e_1,e_2)\) put
\[
 M=\begin{pmatrix}
 \kappa&0&U_1&U_2\\
 0&-\kappa&0&0\\
 0&U_1&0&0\\
 0&U_2&0&0
 \end{pmatrix}.
\]
Differentiate the evaluation matrices by \(h'=T_h+M^t h+h M\) and \(A'=T_A+M^t A\). For instance \(Y'(e)=-T_h(N,e)-\kappa Y(e)-H(U,e)+(c-y_n)U(e)\). In (T1), \(S(N,e)=-F(e,B)+\ell F(e,N)-v_0 B(e)\) and \(\mathsf T Z(C)(N,e)=-a_V W(e)/2\). The \(\phi\) terms cancel in \(S\). The \(NN\) and \(Nk\) components of \(S\) are \(-2F(N,B)\) and \(-\ell v_0\), those of \(\mathsf T Z(C)\) are \(a_V c\) and \(-e_d s_V\). For the Maxwell screen entry \(C^d F_{de}\) contains \(c w(e)\) and \(h(e,v^\sharp)\) contains \(-c w(e)\). The last four rows also follow by splitting (T3). This provides an entrywise check including \(U\), which need not vanish even on a trapped trajectory.

## Lemma T3. Growth in a positive stationary metric

Order the variables of (T5) in eight blocks
\[
 (\phi,y_0),\quad Y,\quad y_n,\quad (H,B),\quad c,\quad W,\quad j,\quad \ell .
\]
Each equation uses only its own block and later blocks. The first three, with \(y=y_0 q+Y+y_n n\), constitute the symbol gauge space \((h,A)=(2q\odot y,\phi q)\), of rank five. The first four give the kernel of the constraint symbols, of rank nine. These statements concern invariant subspaces of the full moving transport. No differential constraints on the wave input are being assumed.

Give the fourth block the norm squared \(|H|_{\rm HS}^2+8|B|^2\) and the other blocks the ordinary Euclidean norms squared. On the fourth diagonal block the two derivatives of the norm contributions are
\(-8\Re\langle H w^\sharp,B\rangle/b\) and \(+8\Re\langle H w^\sharp,B\rangle/b\). Thus the diagonal generator there is skew-Hermitian for every real \(F\), including \(w=0\). To see the sensitivity, with \(H=\operatorname{diag}(1,-1)\), \(w=B=(1,0)\), \(b=1\), changing the sign of the metric-to-Maxwell term makes the derivative \(-16\) and replacing \(B\) by \(-B\) makes it \(+16\). The full list of diagonal real rates, with multiplicities implicit, is
\[
 (-\kappa,-2\kappa),\quad-\kappa,\quad 0,\quad
 \boxed{0},\quad
 \frac{\lambda}{2}(1-2e_d)\frac d b,\quad
 \kappa+\frac{\lambda d}{2b},\quad
 2\kappa+\frac{\lambda d}b,\quad
 \kappa+\frac{\mu d}{2b}.                                      \tag{T6}
\]
At trapping \(\kappa=0\) and \(d/b<0\) on both cones since \(V\) is future timelike and \(dt_*\) positive on future null vectors. The horizon checks in T5 also give nonpositive rates. A past covector gives the same transport in increasing time, as both \(\mathcal B\) and \(H_Gt_*\) change sign. For the parallel choice of \(k\) reflection changes \(k,N\) to \(-k,-N\), changing some component signs while preserving all norms in the construction.

For \(0<\eta\le10^{-6}\) let \(K_{\rm up}\) be any common upper bound on the individual strictly upper block norms of (T5) on the normalized trap and the two horizons. This exists by compactness, including the parameters, with the normalizations just specified. In detail the normalized trap stays in finite phase space by T4, \(b\) and \(d\) there are bounded away from zero, and \(U\) is a smooth projection divided by \(d\). At the horizons \(b=1,\ -d>.395\delta\), where \(\delta=r_c/r_+-1\ge.01\). The set of orthonormal screen frames above these compact sets is compact. A constant upper bound can be taken from the maximum of the sum of all the squared Hilbert-Schmidt norms of the upper blocks followed by a square root. In particular it is unnecessary to place a numerical upper limit on the damping strengths chosen once and for all.

Set
\[
 R_*=1+8 K_{\rm up}/\eta,\qquad
 Q(u,u)=\sum_{j=0}^7 R_*^{2j}|u_j|^2 .
\]
In these weighted variables the strict upper blocks have norms bounded by \(K_{\rm up}/R_*\). Each row sum and column sum of these bounds is at most \(7K_{\rm up}/R_*<\eta\). Cauchy-Schwarz, or the Schur test on the eight block lengths, bounds the operator norm by the same number. Since \(R_*\) is **constant along all rays**, there is no differentiated weight error. Equations (T5)–(T6) now imply
\[
              \tfrac12\,\frac{d}{dt_*}Q(u,u)\le\eta\, Q(u,u).
                                                                    \tag{T7}
\]
The bound is independent of the size of \(K_{\rm up}\). Equivalence constants for the norms can depend on that size. The definition uses intrinsic screen norms, so it is smooth at the polar caps. It is homogeneous of degree zero near trapping by the normalization, and at each horizon it is a base metric by the Killing normalization. Extend each positively from its critical set, using stationary local projections and a partition of unity. The trapped set is separated from the horizons, and the two horizons from each other. Along each invariant set derivatives in its flow direction are unaffected. Strict bounds allow a slight enlargement on open neighborhoods.

For clarity about the operator estimate, let \(W_Q\) denote the quadratic form of the imaginary subprincipal operator in \(Q\), with Hamilton-invariant phase density. The formula is
\[
 W_Q(u,u)=\tfrac12(\nabla_{H_G}Q)(u,u)
                  +\Re Q(\mathcal B(\xi)u,u).
\]
Indeed \(-i\nabla_{H_G}\) contributes the metric derivative on integration by parts. The right side equals \(\tfrac12 H_G[Q(u,u)]\) on transported amplitudes. Equivalently a square root of the positive symbol relative to a fixed base metric gives a stationary elliptic conjugation, with a microlocal parametrix. Its order-one imaginary symbol is the form above in the new variables, by the product rule for the subprincipal operator, as in [Hintz–Vasy, Remark 5.2](https://arxiv.org/pdf/1606.04014#page=48). Write \(\epsilon=\operatorname{sgn}H_Gt_*\). At either critical set we have proved
\[
             \epsilon W_Q\le\eta |H_Gt_*| Q .                     \tag{T8}
\]

For \(\sigma=\varsigma/\hbar+iI\), \(\varsigma=\pm1\), the time component \(\hbar D_{t_*}\) becomes \(-\varsigma-i\hbar I\). In the imaginary symbol divided by \(\hbar\) for the rescaled stationary operator this adds \(-I\partial_{\xi_{t_*}}G=-I H_Gt_*\), evaluated at \(\xi_{t_*}=-\varsigma\). In fact the \(\hbar\)-term from the shift in the order-one symbol itself is of second order after rescaling. At bounded complex frequency the time covariable is zero in the spatial principal symbol. The same formula for the order-one imaginary part uses \(H_Gt_*\) at \(\xi_{t_*}=0\) because the real shift contributes a real scalar term there. This yields the common **signed upper bound**
\[
            \epsilon W_{Q,I}\le(\eta-I)|H_Gt_*|Q .                \tag{T9}
\]
It improves throughout \(I\ge0\). The stationary pseudodifferential conjugator can use the real frozen time frequency throughout. At the spatial fiber boundary use the base metric. For a real positive multiple \(fP\), use the density \(f^{-1}|dg|\). In half-densities this gives the symmetric factor placement \(f^{1/2}P f^{1/2}\), whose subprincipal Poisson corrections from the two factors cancel. On \(G=0\) both \(W_{Q,I}\) and \(H_G\) scale by \(f\), including in (T9).

## Lemma T4. Regular stationary time and trapping loss

Use \(a\) in event units and put \(x=r_-/r_+,\ c_*=r_c/r_+,\ \delta=c_*-1,\ y=(r-1)/\delta\). In this section \(A_r=r^2+a^2,\ \rho^2=r^2+a^2\cos^2\theta\),
\[
 \begin{aligned}
 W&=1+x+x^2+c_*(1+x+c_*)+a^2,\quad
 K=(r-x)(r+1+x+c_*)/W,\quad D=(r-1)(c_*-r)K,\\
 \Theta&=1+a^2\cos^2\theta/W,\quad \Xi=1+a^2/W,\quad
 \Omega_r=a\Xi/A_r .
 \end{aligned}
\]
Let \(r_0\) maximize \(D/A_r\), \(\Omega_0=\Omega_{r_0}\), \(\tau=\delta(\log(K/A_r))'(r_0)\), and \(\beta=1-2y+\tau y(1-y)\). Here a prime on a radial function means \(d/dr\). For regular coordinates
\[
 dt_*=dt_{\rm BL}+\beta A_r\,dr/D,\qquad
 d\phi_*=d\phi_{\rm BL}+\beta a\Xi\,dr/D-\Omega_0dt_* ,
\]
substitution of \(\xi=-\sigma_0 dt_*+\nu\,dr+\xi_\theta d\theta+m_\phi d\phi_*\) gives BL frequency \(E=\sigma_0+\Omega_0m_\phi\) and BL radial momentum \(\nu-\beta B_r/D\), where \(B_r=A_rE-a\Xi m_\phi\). Consequently the positive multiple \(p=\rho^2G/2\) is
\[
 2p=D\nu^2-2\beta B_r\nu-\frac{1-\beta^2}{D} B_r^2+\mathcal L,\qquad
 \mathcal L=\Theta\xi_\theta^2+
       \frac{(\Xi m_\phi/\sin\theta-aE\sin\theta)^2}{\Theta}.
\]
The removable quotient is
\([4-2\tau(1-2y)-\tau^2 y(1-y)]/(\delta^2 K)\).
Thus the time covector is timelike through both horizons since the term \(-A_r^2(1-\beta^2)/D\) dominates \(a^2\sin^2\theta/\Theta\), even on the collars of width .01 in \(y\). Use regular sphere frames at the axis. Tensor covariance of (T1) and the connection in (T2) avoid differentiating singular BL frames at a horizon.

Here is a direct check of the constants needed from the regular symbol and the radial flow. Write a dot for \(H_p\). With \(\mathcal R=B_r^2-D\mathcal L\) the identity \(\dot r^2-\mathcal R=2Dp\) gives \(\ddot r=\mathcal R'/2\) on the null set by differentiating off shell before restriction. The constants \(E,m_\phi,\mathcal L\) commute with \(p\). In the exterior
\[
 .69<K<.77,\quad 0<K'<1.17,\quad K''<.572,\qquad
 D''=-2K+2\delta(1-2y)K'+\delta^2y(1-y)K''<-1.30 .
\]
These follow by the endpoint bounds on the factors of \(K\). Thus \((A_rD'-2rD)'=A_rD''-2D<0\), ensuring a unique maximum. The formula for \((\log(K/A_r))'\) gives \(-.014<\tau<0\) and \(|y_0-1/2|<.002\) there. The angular inequality \(|B_r-\rho^2 E|\le a\sqrt{\Xi\mathcal L}\) gives
\[
 \mathcal R''=8r^2E^2+4EB_r-D''\mathcal L
              \ge11E^2+1.11\mathcal L.
\]
At a trapped double root normalize \(\mathcal L=1\), possible since \(\mathcal L=0,\ B_r=0\) would force a zero exterior covector. There \(|B_r|=\sqrt D,\ D'=4rEB_r\) and \(|E|\le\sqrt D+a\sqrt\Xi<.225\). From \(D'=\delta(1-2y)K+\delta^2 y(1-y)K'\) we get \(|1-2y|<.61\), so
\[
 .195<y<.805,\qquad .329\delta<\sqrt D<.439\delta .
\]
Since \(B_{r_0}=A_{r_0}\sigma_0\) and
\(|B_r-B_{r_0}|<2(1.03)(.307)\delta(.225)\),
we have \(.16\delta<|\sigma_0|<.60\delta\) with the sign of \(B_r\). In particular large azimuthal momenta cannot move this trap into the zero stationary energy set. The angular term in
\[
 \dot t_*=-\partial_{\sigma_0}p
      =A_r B_r/D+a(\Xi m_\phi-a E\sin^2\theta)/\Theta
\]
has absolute value at most \(a\) by \(\mathcal L=1\). The radial time correction vanishes since \(\dot r=0\). Thus \(78<|\dot t_*|<340\) with sign \(\operatorname{sgn}\sigma_0\). This verifies that the trapping sign in (T9) equals \(\varsigma\) in either rescaled family. A reversal of the principal sign to orient propagation reverses the skew symbol at the same time.

Linearization of \((\dot r,\ddot r)\) transverse to the double root at fixed constants gives \(q_*=\sqrt{\mathcal R''/2}>.74\) as the positive Mino rate. Equivalently, if \(r_d\) solves \(\mathcal R'(r_d)=0\), factor \(\mathcal R(r)-\mathcal R(r_d)=(r-r_d)^2 q(r)^2\) with the smooth positive root. The defining functions \(\dot r\pm(r-r_d)q(r)\) have logarithmic rates \(\pm(q+(r-r_d)q')\) on the characteristic set. The rate per unit \(t_*\) exceeds \(.74/340>.002\). For the homogeneous rates at fixed \(|\xi_{t_*}|=1\), divide the Mino rates and time speeds by \(|\sigma_0|\). For \(G\) multiply further by \(2/\rho^2\). The corresponding factors are positive and bounded, with the time changes also acting on the normal quotient. We get
\[
 \begin{array}{c|c|c|c}
 \text{symbol} & |H t_*|\text{ upper bound} &
 \text{normal rate lower bound} &
 \text{signed imaginary upper bound for } I\ge-10^{-6}\\ \hline
 p & 340/.0016=212500 & .74/.018>41 & .425\\
 G & 425000 & 2(.74)/(1.105\cdot.018)>70 & .85
 \end{array}
\]
The last column uses (T9) with any \(0<\eta\le10^{-6}\). Both bounds lie strictly below half the corresponding normal expansion. This is the one-sided test of [Hintz–Vasy, Theorem 4.7](https://arxiv.org/pdf/1404.1348#page=37) with the bundle interpretation of [their Theorem 5.4](https://arxiv.org/pdf/1606.04014#page=49). Strict margins persist for nearby energies in a compact trapping neighborhood by smoothness of the extended symbol and rates. In particular every smaller positive depth is allowed in this comparison. The table concerns the local high-frequency loss and does not locate bounded-frequency poles.

## Lemma T5. Conormal sign and complementary thresholds

At \(i=1,c_*\) put \(\epsilon_i=\beta(i)\) and
\(K_i=\partial_{t_*}+(\Omega_i-\Omega_0)\partial_{\phi_*}\).
Its dual there is \(\epsilon_i\rho_i^2\,dr/A_i\) and the radial derivative of its squared norm is \(-D'(i)\rho_i^2/A_i^2\). The Killing identity gives
\[
 \nabla_{K_i}K_i=\kappa_i K_i,\qquad
 \kappa_i=\frac{|D'(i)|}{2A_i}=\frac{\delta K(i)}{2A_i},
 \qquad .003<\kappa_i<.371\delta .
\]
Both signs are positive in these future charts. The damping covector in regular coordinates has the form
\[
 V^\flat=-E_d dt_*+\frac{A_r(J+E_d\beta)}{D}dr
        +\frac{a\sin\theta\sqrt{\Theta-E_d^2}}{\Theta}\,d\theta,\qquad
 E_d=\sqrt{(D/A_r)(r_0)},\quad
 J=\operatorname{sgn}(r-r_0)\sqrt{E_d^2-D/A_r}.
\]
Smoothness uses the nondegenerate maximum and \(J(i)=-E_d\epsilon_i\). Its squared norm multiplied by \(\rho^2\) is \(A_r^2(J^2-E_d^2)/D+a^2\sin^2\theta=-\rho^2\). Pairing in the exterior with the future Carter direction \(\partial_{t_*}+(\Omega_r-\Omega_0)\partial_{\phi_*}\) gives \(-E_d<0\), fixing the time orientation. Testing \(D/A_r\) at the midpoint gives
\[
 -d=-g(V,K_i)=E_d\ge\delta\sqrt{.69/(4\cdot1.105)}>.395\delta .
\]
Thus in (T6) for \(k=K_i\) all four constraint rates are negative, including \(2\kappa_i-\lambda E_d\). The gauge and physical rates are nonpositive. This verifies the horizon premise of (T7). The boosts in (T5) would be lost if the Killing generator were treated as affine.

Write \(\varrho=|\nu|^{-1}\) near either conormal \(\xi=\nu\,dr\), \(\epsilon=\operatorname{sgn}(\epsilon_i\nu)\), \(\beta_{i,0}=|D'(i)|/\rho_i^2\). Directly from the regular symbol,
\[
 \epsilon\varrho H_G\log\varrho=\beta_{i,0},\qquad
 \epsilon\varrho H_G t_*=\beta_{i,0}/\kappa_i .
\]
The horizon \(Q\) is a smooth base metric, so (T8) gives the radial endomorphism estimate
\[
 \widehat\beta_i=-\epsilon\varrho\,Q^{-1}W_Q/\beta_{i,0}
       \ \ge -\eta/\kappa_i\ I_{14}\ \ge -\tfrac14 I_{14}.
\]
In this inequality \(Q^{-1}W_Q\) denotes raising the form by the positive metric. For a spatial commutant with symbol \(a=\varrho^{-s+1/2}\) near the set, divide the signed bulk
\(\epsilon((H_Ga^2)Q+2a^2 W_{Q,I})\) by \(2a^2\beta_{i,0}/\varrho\). The result is bounded above by
\[
             -\left(s-\tfrac12-\frac{\eta-I}{\kappa_i}\right)Q .
\]
This sign is strict at every \(s\ge 1\) and \(I\ge-10^{-6}\) in event units. The supported adjoint has the same real principal symbol and the opposite imaginary symbol. At order \(1-s\) the weight and skew terms have the opposite sign after division by the corresponding factor, giving the complementary below-threshold sign. This verifies the local threshold comparison for the actual coupled pencil. The cutoff terms, global propagation and support conventions at the spacelike exits are treated in Lemmas F1–F6.

# Stationary graph estimates on the extended slice

Work in each member's event units, \(t=t_*\), \(X=[-\epsilon,1+\epsilon]_y\times S^2\), \(r=1+(c-1)y\), with a fixed positive admissible \(\epsilon\le .01\). Write \(A_p(\sigma)=\widehat P_p(\sigma)\), \(b=\Im\sigma\), \(\alpha=10^{-6}\), \(s\ge6\) real. The parameter \(p\) ranges over the closed block and charge circle. The symbol \(G\) has signature \((-+++)\), with \(D_t=-i\partial_t\). All statements are for the wave system of the gauge and data construction (1)–(9), with the fixed stationary damping choices. Lemma T5 supplies its horizon norm. The normalization is harmless for uniformity. In the fixed reference time \(T=L_0t\), a frequency \(\sigma\) becomes \((L/L_0)\sigma\) in event time, \(L=r_+\). The ratio and inverse are bounded, so one can reduce the lower strip width by \(\max(1,\sup L/L_0)\) and enlarge the upper bound. The constant row and unknown scalings in the stationary family are uniformly invertible.

Here are the two bounded-frequency estimates. Bars denote restriction from a slightly larger closed slice \(\widetilde X\) with the quotient norm. Dots denote distributions in the indicated Sobolev space of \(\widetilde X\) supported in \(X\). Extend the coefficients slightly across each face. Use \(A=A_p(\sigma)\) and the spatial formal adjoint \(A^*\) in a smooth positive pairing. For every compact frequency set in \(b\ge-\alpha\),
\[
\begin{aligned}
 \|u\|_{\bar H^s}&\le C\big(\|Au\|_{\bar H^{s-1}}+
                             \|u\|_{\bar H^{s-1/2}}\big),\\
 \|v\|_{\dot H^{1-s}}&\le C\big(\|A^*v\|_{\dot H^{-s}}+
                             \|v\|_{\dot H^{1/2-s}}\big).
\end{aligned} \tag{F}
\]
The graph conditions require all terms at the displayed orders, with \(A^*v\) taken **across** the faces. Constants are uniform in \(p\). Lemmas F2–F4 also give (S) and (E) for \(Q_h=h^2 A_p(\sigma)\), \(h=|\Re\sigma|^{-1}\to0\), \(-\alpha\le b\le B_0\) for any fixed \(B_0>0\). These cover fiber infinity and the two exit strips in the high-energy proof.

We use finite-time hyperbolic energy and the ordinary pseudodifferential calculus. For comparison with the local estimates see [Vasy, §§2.3–2.4, 2.8, Propositions 2.9–2.10](https://arxiv.org/pdf/1012.4391#page=18), including real principal type propagation, ellipticity and the radial commutator. For the spacelike truncation and the system threshold compare [Hintz–Vasy, §2.1](https://arxiv.org/pdf/1306.4705#page=22) and [Hintz–Vasy, (5.2)–(5.4), Remark 5.2 and Theorem 5.4](https://arxiv.org/pdf/1606.04014#page=47). We give the sign, localization, domain and boundary arguments below. They use the actual flow and skew symbol, independently of any Fredholm assertion for a particular black hole metric.

## Lemma F1. Which spatial rays have to be estimated?

Here \(-\tau\) denotes the **real** temporal covector. It is zero in the spatial homogeneous problem, including the boundary of the semiclassical fiber compactification, and is \(-\operatorname{sgn}\Re\sigma\) in finite semiclassical phase space. Use the symbol from Lemma T4 with \(m\) the azimuthal momentum and \(L\) now the angular integral. In particular set
\[
 M=\rho^2/2,\quad p_{\rm M}=MG
 =\tfrac12(D\nu^2-2\beta B\nu-H_* B^2+L),\qquad
 E=\tau+\Omega_0m,\quad B=(r^2+a^2)E-a\Xi m .
\]
Here \(\nu\) is the regular \(dr\) momentum, \(\eta=\xi_\theta\), and \(H_*=(1-\beta^2)/D\) with the smooth extension from T4. The symbol uses the two-sphere cotangent bundle, including the axes. Indeed \(\Theta\eta^2+\Xi^2m^2/(\Theta\sin^2\theta)\) is \(\Theta\) times the round norm squared plus a smooth coefficient times \(m^2\), since \(\Xi-\Theta\) is divisible by \(\sin^2\theta\). Thus \(L+E^2\) is uniformly equivalent to the sum of \(\tau^2\) and the squared round angular norm. This follows by positivity in regular coordinates and compactness. In particular the statements below include large latitudinal as well as large azimuthal covectors.

The temporal and exit checks use the regular symbol, with \(A_r=r^2+a^2\),
\[
 \rho^2G(dt)=-H_* A_r^2+a^2\sin^2\theta/\Theta<0,\qquad
 \rho^2G(dr)=D,\qquad
 \rho^2g^{-1}(dt,dr)=\beta A_r .
\]
In fact \((c-1)^2 K H_*>3.96,\ 0<K<1\) on the extended slice, with \(D=(r-1)(c-r)K\). At the two outer faces \(D<0\), and the pairing of \(dt\) with the outward conormal is strictly negative. These conditions persist on a short common extension.

Use the orientation of increasing \(t\), i.e. the signed flow \(\varepsilon H_{p_{\rm M}}\), \(\varepsilon=\operatorname{sgn}H_Gt\). This splits the nonzero null set because \(dt\) is temporal. Negating the full covector interchanges the signs and identifies these oriented base trajectories. We check the future covector case. In the exterior \(B>0\) by pairing with the future timelike vector \(\partial_t+(\Omega_r-\Omega_0)\partial_\phi\). From separation,
\[
 v=H_{p_{\rm M}}r=D\nu-\beta B,\qquad
 v^2=\mathcal R=B^2-DL,\qquad H_{p_{\rm M}}v=\mathcal R'/2 .
\]
For clarity the off-shell identity is \(H_{p_{\rm M}}v=\mathcal R'/2+D'p_{\rm M}\). Differentiate \(v^2=\mathcal R+2D p_{\rm M}\) along the flow, cancel \(2v\) on its dense nonzero set, extend by continuity, and only then restrict to the null cone. The exterior bound \(\mathcal R''\ge11E^2+1.11 L\) and the double-root bound \(|\tau|>.16(c-1)\sqrt L\) are the trapping inequalities in Lemma T4. If \(L=0\) and \(E\ne0\), then \(|B-\rho^2 E|\le a\sqrt\Xi\sqrt L\) excludes a root. If \(E=L=0\) there is no nonzero exterior characteristic. For all remaining data strict convexity gives at most one simple turn along a trajectory, because the interval between distinct roots is forbidden. A simple turn has nonzero acceleration. An interior double root is the only possible limiting radius away from the horizons, and a ray staying in the interior away from both horizons for all time has constant radius. In particular \(\tau=0\) excludes that trapping and both of its tails. One can see the zero-frequency exclusion directly since \(B(r_0)=0\) makes \(\mathcal R(r_0)<0\) for \(L>0\), incompatible with a zero minimum.

At a horizon \(i\in\{1,c\}\) put \(\epsilon_i=\beta(i)=+1,-1\), respectively. A ray reaching it from the exterior has \(B_i>0\). Vanishing \(B_i\) would give a forbidden adjacent interval if \(L>0\), and the \(L=0\) test above excludes the remaining case. In the future direction an escaping exterior ray has \(v\to-\epsilon_i B_i\). It crosses smoothly through the future chart by
\[
 \nu=(v+\beta B)/D=(H_* B^2-L)/(v-\beta B).
\]
The opposite root at a past endpoint gives \(|\nu|\to\infty\) with bounded angular and time momenta. Its limit in direction is conormal. Every finite transverse horizon crossing is outward, as is also seen from the future null conormal orientation. A finite null covector tangent in velocity there must generate the horizon, hence is proportional to \(dr\).

In the open collars \(D<0\), radius is temporal and strictly monotone with the future directed towards its local exit. There is no infinite delay on any closed subcollar, by compactness of normalized null directions. A backward ray reaching a horizon with \(B_i\ne0\) obeys the same removable-root or conormal alternative. If \(B_i=0,\ L>0\), then \(v^2\sim |D|L\) and \(|\nu|\asymp |r-i|^{-1/2}\), again a conormal limit. The simultaneous case \(B_i=L=0\) would force \(E=m=0\), impossible in the open collar. Thus every spatial homogeneous ray off the radial sets starts at one of them and reaches an exit in the chosen orientation. A finite semiclassical ray can additionally have a trapped past or future limit. A ray escaping in the future cannot return through any exit.

Off the generalized radial sets, the spatial homogeneous Hamilton field projects to a nonzero vector on the cosphere. Otherwise homogeneity and uniqueness would fix the projected point, giving constant radius, already excluded. This also covers a vanishing spatial base velocity at a turn. At finite semiclassical characteristic points \(\tau=\pm1\), Euler homogeneity in all covariables gives nonzero spatial fiber differential since \(\partial_\tau G=-H_G t\ne0\). Ordinary real principal type estimates therefore apply in the indicated regions. With radial neighborhoods and exit strips fixed, the propagation paths required at fiber infinity have finite subcovers also over parameters. Indeed each nonradial point reaches the required open neighborhood in finite rescaled time in the appropriate direction, and the same finite path works after a small perturbation. Use closed subsets outside smaller radial neighborhoods for this compactness argument.

## Lemma F2. Graph cores and a one-sided estimate at a spacelike exit

The stationary pencil differs from \(A_p(0)\) by a polynomial family of operators of order at most one. For each fixed \(p\), frequency-independent graph domains with their sum norms are
\[
 \mathcal X_p^s=\{u\in\bar H^s:A_p(0)u\in\bar H^{s-1}\},\qquad
 \mathcal D_p^{1-s}=\{v\in\dot H^{1-s}: A_p(0)^*v\in\dot H^{-s}\}.
\]
Both are complete by distributional closedness. We use a fixed pairing for comparisons in \(p\). Changing the density and bundle metric corresponds on the dual side to multiplication by a smooth invertible matrix.

Smooth restrictions form a graph core for the first domain. To check this at a face take local coordinates \(x_n\ge0\), localize with smooth cutoffs and mollify by
\(J_\delta u(x)=\int\varphi(z)u(x+\delta z)\,dz\)
with \(\varphi\) smooth of integral one supported in a ball in \(z_n>0\). On the half-space both \(J_\delta u\) and \(J_\delta Au\) use only interior values. Each converges in its own restriction norm by applying the approximate identity to an extension. In computing \([A,J_\delta]u\) one may use any \(H^s\) extension of \(u\). The commutators are uniformly of order one since the scalar Fourier multipliers \(\widehat\varphi(-\delta\xi)\) have uniform order-zero symbol bounds. They converge strongly \(H^s\to H^{s-1}\) by uniform boundedness and convergence on smooth inputs. The localization commutators also have order one. Taking the opposite shift for supported distributions on \(\widetilde X\) proves density of smooth interior tests in \(\mathcal D_p^{1-s}\), including negative orders. These arguments justify smooth approximation for all the estimates with each parameter fixed. In particular the dual of the restriction norm is exactly the stated supported space. Smooth interior tests annihilate the kernel of restriction, and the same inward approximation without the equation is dense among all supported distributions at the dual order. Conversely any such annihilator has support in \(X\). No graph extension theorem across an exit is needed.

Near one exit choose a closed strip \(J\) wholly in \(D<0\), using outward radial distance \(y'\) as time there. Let \(J_{\rm end}\) be a terminal portion. Choose \(\psi=1\) near \(J_{\rm end}\), zero near the initial slice of \(J\), with derivative supported in an open interior strip \(J_{\rm in}\Subset J^\circ\). We claim
\[
 \|u\|_{\bar H^s_h(J_{\rm end}\times S^2)}
 \le C\big(h^{-1}\|Q_hu\|_{\bar H^{s-1}_h(X)}
              +\|u\|_{\bar H^s_h(J_{\rm in}\times S^2)}\big).
 \tag{E}
\]
At bounded frequency use \(h=1,\ Q_h=A\).

To prove this choose an integer \(n\) nearest \(\Re\sigma\). In the wave equation replace \(\partial_t\) by \(\partial_t-i(\sigma-n)\) and let \(t\) run over a circle of length \(2\pi\). This is an auxiliary Cauchy problem in **radial** time with compact spatial slice \(S^1\times S^2\). The coefficients of the shift are bounded on each band. The principal metric is unchanged and the radial slices are uniformly spacelike. On \(w=e^{-int}\psi u\) this operator gives
\[
 e^{-int}\big(\psi A u+[A,\psi]u\big).
\]
The finite-time zero-data energy bound is from joint \(H^{s-1}\) of this right side to joint \(H^s\) of \(w\). For integer orders commute tangential derivatives up to \(s-1\) in the first-order energy, use the equation for the remaining normal derivatives and integrate over the fixed slab. Equivalently commute all jets through order \(s-1\), absorbing order \(s\) commutators by Gronwall. All jets initially vanish. Interpolate the linear solution maps for fractional orders with an initial cutoff on the input which is one on the support in question. This keeps a fixed vanishing interval at the initial slice.

For \(j=s,s-1\), the joint norm of \(e^{-int}f\) is equivalent to \(h^{-j}\|f\|_{\bar H_h^j}\). On the extended product this follows by Fourier decomposition with \(1+n^2\asymp h^{-2}\). On restriction project any extension back to the \(n\)-th mode before taking the quotient norm. Finally \(h^2[A,\psi]\) is \(h\) times a uniformly bounded semiclassical operator of order one supported in \(J_{\rm in}\). These facts give (E) with no loss on the incoming norm. Taking a partition with overlap covers up to the face in the restriction norm. In the supported dual problem, \(v=0\) beyond the face. All characteristic rays there are transverse since \(dr\) is timelike. Propagate on \(\widetilde X\) **from beyond** the exit using \(A^*v\) in its supported norm. This allows boundary distributions in the forcing.

## Lemma F3. Horizon sign and both radial estimates

For this calculation multiply the pencil on the left by \(M\), changing the metric volume density to \(M^{-1}\) times itself. The new adjoint is \(MA^*\) in terms of the former adjoint. Transport and the skew symbol scale by \(M\). Use the stationary positive horizon metrics of Lemma T5, extending into the collars. Set \(d=|\nu|^{-1}\) near either conormal. In the semiclassical calculus \(\nu\) denotes semiclassical momentum. At fiber infinity on the radial set,
\[
 \varepsilon=\operatorname{sgn}(\epsilon_i\nu),\qquad
 \varepsilon d H_{p_{\rm M}}\log d=\gamma_i=|D'_i|/2,\qquad
 \varepsilon d H_{p_{\rm M}}t=\gamma_i/\kappa_i,\qquad
 \kappa_i=|D'_i|/(2(i^2+a^2))>.003 .
\]
These follow by differentiating the regular symbol in F1. The radial set is \(r=i\) with angular covector zero in the spatial cosphere. It may have a nontrivial base rotation. On the characteristic compactification \(d^2p_{\rm M}=0\) locally determines \(r\) by the nonzero radial derivative. Thus
\[
 q=d^2(L+E^2),\qquad
 \varepsilon d H_{p_{\rm M}}q=2q\,\varepsilon d H_{p_{\rm M}}\log d
\]
gives a positive quadratic defining function and strict expansion in the chosen direction. At classical infinity it measures angular ratios. For \(\tau=\pm1\) it also controls \(d^2\). The identity even holds off shell since \(E,L\) commute with \(p_{\rm M}\). A cutoff in \(r\) isolating one horizon can be chosen with its transition elliptic when \(q\) is small. This verifies the generalized source condition for both sheets.

Let \(W=\sigma_1((P-P^*)/(2i))\) use the spacetime density and horizon metric. The imaginary order-one symbol for \(MA\) at spatial infinity is the restriction of \(M(W-bH_Gt)\) to zero temporal covector. Indeed substitution of \(-\Re\sigma-ib\) for \(D_t\) in the real quadratic symbol contributes \(-b\partial_{\xi_t} G\) at degree one. Stationarity gives the same half-density correction in the spatial variables. For \(M Q_h\) the skew symbol divided by \(h\) has the same boundary value after multiplication by \(d\), by the identical expansion at real temporal covector \(-\tau\). Write \(W_b\) for the corresponding imaginary symbol including \(M\). By Lemma T5,
\[
 \varepsilon d W_b=-\gamma_i(\widehat\beta_i+b/\kappa_i),\qquad
 \widehat\beta_i\ge -\tfrac14 I
\]
at the radial set. Scalar summands in matrix formulas multiply the identity.

Use the whole conormal over each sphere as one invariant set. The commutant can be quantized globally with scalar principal symbol. This keeps coordinate cutoffs from introducing an extra principal term along the base rotation. Take the real scalar commutant symbol \(a=d^{-s+1/2}\chi(q)\) with \(\chi\) nonnegative, one near zero and decreasing to zero. Suppress the elliptic transition in \(r\) and the harmless bounded-frequency smoothing cutoff in the classical calculus. In the signed commutator
\(\varepsilon i((MA)^*C^*C-C^*CMA)\), \(C=\operatorname{Op}(a)\), or its semiclassical version with \(A\) replaced by \(Q_h\) and division by \(h\), the principal bulk is
\(\varepsilon(H_{p_{\rm M}}a^2+2W_b a^2)\).
The coefficient from the weight and skew terms, divided by \(2a^2/d\), at the radial set is
\[
 -\gamma_i\big[(s-\tfrac12+b/\kappa_i)I+\widehat\beta_i\big].
\]
The bracket is bounded below by \(s-\tfrac34-\alpha/.003>5\), including the bottom edge. The derivative of \(\chi^2\) contributes nonpositively. For \(A^*\) at order \(1-s\) the weight and skew coefficient changes sign exactly. Use the opposite commutator sign and pay a norm of order \(1-s\) on the annulus where \(\chi\) changes. Its points are reached by reverse propagation from beyond the exits at bounded frequency. Thus the dual argument needs the *same* lower bound on \(\widehat\beta_i\), even if the positive eigenvalues are large.

Here are details on the size of the errors. Work first on the smooth cores of F2. In the classical calculus apply the matrix sharp Gårding inequality to the signed bulk with coercive sign after subtracting a small constant times \(d^{-2s}\chi^2 I\), treating the elliptic transition by a parametrix. This bounds the squared \(L^2\) norm for the symbol \(d^{-s}\chi\), up to a constant times \(\|u\|^2_{\bar H^{s-1/2}}\) and forcing errors. In pairing the commutator one uses
\[
 \|C^*Cu\|_{H^{1-s}}\ \lesssim\
 \|\operatorname{Op}(d^{-s}\chi)u\|_{L^2}
       +\|u\|_{\bar H^{s-1}},
\]
with matching localizers understood. This follows by factoring the principal symbol after applying the order \(1-s\) multiplier. Cauchy's inequality absorbs the first term paired with \(\|MAu\|_{\bar H^{s-1}}\). This proves the radial part of (F). For the dual the same calculation with \(1-s\) gives the second line of (F) locally with the additional annular norm described above. All microlocalizations here lie strictly inside the extended slice.

In the semiclassical version the corresponding localized bound is
\[
 \|B_1u\|_{H_h^s}
 \le C\big(h^{-1}\|Q_hu\|_{\bar H_h^{s-1}}
          + h^{1/2}\|B_2u\|_{H_h^s}\big)
       +O(h^\infty)\|u\|_{\bar H_h^s},
\]
where \(B_1\) is of order zero inside the region \(\chi=1\) and \(B_2\) of order zero equals one on a slightly enlarged commutant support in the symbol sense. Indeed the Gårding and composition errors are \(h\) times quadratic forms of order \(2s-1\) on that larger support. The elliptic transition has an all-orders parametrix, and insertion of \(B_2\) on the errors costs only residual terms by separated microsupports. The pair with the forcing costs \(h^{-1}\) by the commutator identity. Choose finitely many nested cutoffs inside the strict region for each prescribed \(N\) and iterate \(2N\) times. This gives \(O(h^N)\|u\|_{\bar H_h^s}\) with the same \(h^{-1}\) forcing loss. It would be insufficient to read an arbitrarily high power of \(h\) merely from a remainder of low Sobolev order.

### Lemma F3a. Uniform propagation with an arbitrary semiclassical remainder

We detail the finite-segment estimate used in F4 and H2, including which loss occurs at fiber infinity. On an interior flow segment disjoint from the radial sets use \(\rho=\langle\xi\rangle^{-1}\) and either sign \(e\) of propagation. Consider \(L=MA\) at bounded classical frequency or \(L=M Q_h\) in the semiclassical calculus, or their adjoints in a smooth positive pairing. For a terminal cutoff \(B\) take initial and tube cutoffs \(B_0,G_1\) with slightly larger supports in the specified neighborhoods of the initial point and segment. With \(j\) fixed, a finite family of such cutoffs yields
\[
 \|Bu\|_j\le C\big(\|B_0u\|_j+h^{-1}\|G_1 Lu\|_{j-1}
             +h^{1/2}\|G_2u\|_{j-1/2}\big)
   +C_Nh^N\big(\|u\|_j+\|Lu\|_{j-1}\big).
\]
Here \(G_2\) is elliptic on the closed smaller tube, the semiclassical norms are used with \(h\) small, and spatial cutoffs on the right can always be replaced by global norms. In the classical estimate the separated microsupport remainders with interior base cutoffs are smoothing, and their compositions with \(L\) remain smoothing by the differential product rule. Hence their norms are controlled by \(C\|u\|_{j-1/2}\). This uses the order of the classical remainders directly. The powers of \(h\) in the final error refer only to the semiclassical estimate. The cutoffs can be nested with strict inclusions as often as prescribed. Consequently one can replace the term with \(h^{1/2}\) by \(C_Nh^N\|u\|_j\) with an enlarged initial cutoff and the same forcing power.

**Proof.** The vector field \(e\rho H_{p_{\rm M}}\) is smooth up to \(\rho=0\) in fiber compactification and tangent to that face. The classical case uses its restriction there. At a nonzero point of this field choose a transverse disk (a half-disk at the boundary) and flow coordinates \((s,z)\) from this disk so the vector field is \(\partial_s\). In the boundary case flow preserves the face and the construction follows also by extending the smooth field across it. Flow boxes on fixed short intervals persist for nearby parameters with all derivatives uniformly bounded by smooth dependence and invertibility at the limiting disk. Use a scalar test of order \(j-1/2\)
\[
 a=\rho^{-j+1/2}e^{-K s}\chi_-(s)\chi_+(s)\chi_0(z).
\]
Here \(\chi_-\) rises from zero to one in the given initial set and \(\chi_+\) falls from one to zero after the terminal cutoff. Choose \(\chi_0\) constant on trajectories and one on a narrower tube. In the classical case take the homogeneous extension and cut off small frequencies. Modulo order \(2j-1\) times \(h\), the symbol of \(ei(L^*C^*C-C^*CL)/h\), \(C=\operatorname{Op}(a)\), is
\[
 e H_{p_{\rm M}}a^2+2e a^2W_L,\qquad
 W_L=\sigma\big((L-L^*)/(2ih)\big).
\]
After extracting \(\rho^{-1}a^2\), the logarithmic frequency derivative is bounded by \(|2j-1|\sup|\partial_s\log\rho|\), finite by tangency. The matrix term has norm at most \(2\sup\|\rho W_L\|\). Choose \(2K\) exceeding their sum by 2. Only the rising transition requires an incoming norm. The bound is thus from above by \(-2\rho^{-1}a^2 I+C\rho^{-2j} b_0^2 I\), where \(b_0\) is supported on the prescribed initial set. The estimate holds on the flow box off shell as well. If the box meets only the compact frequency region, these formulas hold with all the powers of \(\rho\) bounded above and below.

Apply matrix sharp Gårding to the difference after retaining one coercive copy of \(\rho^{-1}a^2\). Products of symbols and the quantization of this square contribute \(O(h)\) quadratic errors of order \(2j-1\), localized on the enlarged box by inserting \(G_2\) on both sides. Factor \(\langle hD\rangle^{1-j}C^*C\) at leading order as an order-zero multiplier times \(\operatorname{Op}(\rho^{-1/2}a)\), with \(h\) times an order \(j-1\) error. This bounds the commutator pairing by a small multiple of the coercive norm squared, a localized lower error and \(C h^{-2}\|G_1Lu\|_{j-1}^2\). The spatial bases of the cutoffs lie strictly inside, so one can insert compactly supported base cutoffs, extend by zero after that localization, and use arbitrary restriction extensions outside. Terms with separated microsupports are \(O(h^N)\) in any fixed finite range of orders, using a longer symbol expansion as needed. A parametrix on the terminal support now gives the estimate. A finite chain of overlapping boxes gives one along a segment, since the incoming norm in each successive box lies inside the preceding terminal set. For nesting take \(2N+2\) slightly larger complete tubes. Each residual at a smaller tube is bounded using the next estimate at order \(j\), with residual factor \(O(h^{1/2})\). Their initial transitions stay in the original enlarged initial set. Summing this finite geometric sequence proves the stated replacement. Constants may depend on \(N\) and on the segment. No number of boxes grows as \(h\) decreases. \(\square\)

### Lemma F3b. Passage to the graph in the moving problem

Estimates (F), (E), (S) and F3a, proved on smooth inputs, pass to the indicated maximal graphs at exactly their displayed orders. This includes the dual support condition and both singular limits, variation of the parameter and \(h\to0\).

**Proof.** At a fixed parameter and \(h>0\), equivalence with the classical graph topology follows by comparison of the multipliers \(1+h^2|\xi|^2\) and \(1+|\xi|^2\), by the first-order difference \(A(\sigma)-A(0)\), and by multiplication by \(h^2\ne0\). None of these equivalence constants enters a uniform estimate. F2 gives an approximating sequence in that topology. Every term in the estimate, after the commutator has been bounded on smooth functions, is a continuous seminorm of either the state or its graph image. In particular there is no need to evaluate the raw pairing of a rough state against a differential commutator of order \(2s\). The dual argument with the opposite mollification shift uses the *whole* image \(A^*v\), including boundary terms. Taking the limit preserves each constant exactly. Along a sequence \((p_j,h_j)\), choose the \(j\)-th approximant with errors below \(h_j^j\) in both semiclassical graph components at \((p_j,h_j)\). After a finite number of factors \(h_j^{-1}\), these errors tend to zero to every fixed power. At bounded frequency use \(1/j\) in both components. This proves transfer before any measure limit or moving-parameter compactness argument. In particular the approximant never has to belong to the graph at a different parameter with a uniform norm. \(\square\)

## Lemma F4. Propagation and compact errors

At bounded frequency propagate the first radial estimate along the oriented spatial flow to every characteristic point outside the final exit strips, then use (E). For the second estimate propagate from outside \(X\) back to every nonradial point needed, in particular the two transition annuli, then apply the dual radial estimate. Elliptic estimates cover the complement of the characteristic set. The finite coverings in F1 localize this argument. Ordinary propagation over each compact flow segment controls order \(j\) by the incoming order \(j\), forcing order \(j-1\) and a lower-order norm, for \(j=s,1-s\) respectively. One may take this last norm at \(j-1/2\) by the local commutator estimate. For systems the principal symbol is scalar, so multiplying the scalar escape weight on the segment by a sufficiently steep exponential in flow time absorbs the bounded matrix of subprincipal terms. The norms of the matrices may depend on the fixed damping constants and frequency compactum. The combined estimates are (F), first on the cores and then by completion. This proves both estimates without an adjoint boundary condition on a horizon.

For the semiclassical problem, over any closed interior substrip of \(X\), one has a neighborhood of the entire spatial cosphere in the fiber compactification on which
\[
 \|B_1u\|_{H^s_h}
 \le C_N\big(h^{-1}\|Q_hu\|_{\bar H^{s-1}_h}
                  +h^N\|u\|_{\bar H^s_h}\big)
 \tag{S}
\]
for order-zero cutoffs \(B_1\) microsupported there with interior base support, and every fixed \(N\). To see this, flow on the boundary of the compactification with the Hamilton field divided by a positive order-one symbol comparable to \(\langle\xi\rangle\). It agrees there up to speed with the spatial homogeneous flow of F1. The source neighborhoods from F3 are open in the entire compactification. Every characteristic point at infinity outside the smaller source neighborhoods has a finite backward segment into them. For the substrip in question such segments stay in the interior, since no backward ray crosses an exit outwards. Continuous dependence yields open tubes also on the finite side, with a uniform finite cover over parameters and the two signs. On each tube the semiclassical counterpart of propagation costs \(h^{-1}\) on \(Q_hu\) and a constant on incoming \(\|u\|_{H_h^s}\). This follows from the same real principal type commutator divided by \(h\) with order \(s-\tfrac12\) weight. The lower errors gain \(h^{1/2}\) in norm on a slightly larger tube. Nest tubes along the whole finite segment as in F3a to get the arbitrary \(h^N\) remainder. The estimate at the start of each segment is already available with that remainder. Elliptic points are dealt with by the semiclassical parametrix. This proves (S) and in particular rules out an independent loss from the end \(|\xi_{\rm spatial}|\gg |\Re\sigma|\).

At bounded co-rotating frequency, (F) instead applies directly. A sequence of unit \(\bar H^s\) states escaping to spatial infinity in frequency has lower norm tending to zero, so its \(\bar H^{s-1}\) residual cannot tend to zero. This applies when the azimuthal momenta tend to infinity even though the Boyer–Lindquist frequencies \(\Re\sigma+\Omega_0m\) then need not stay bounded. For instance the weak limit of a bounded sequence in distinct axial Fourier spaces is zero, by the circle action in invariant Sobolev norms, and compact embedding gives the claimed lower-norm convergence. No angular separation of the coupled operator enters (F).

## Lemma F5. Index, dual domains and high imaginary frequencies

Set \(Z=\bar H^s,\ Y=\bar H^{s-1}\). The graph norm of \(u\) is bounded by the right side of the first estimate in (F) on any frequency compactum, since \(A_p(0)-A\) has order at most one. The error map into \(\bar H^{s-1/2}\) is compact by Rellich. Hence the kernel is finite dimensional and the range closed. Indeed a sequence in the kernel unit ball has a convergent subsequence in the lower norm and thus in the graph by the estimate. If the range estimate failed on a closed complement to the kernel, a unit sequence there with vanishing residual would likewise converge in the graph to a unit kernel vector.

Use the stationary sesquilinear pairing, linear in the first entry. The Banach adjoint of the bounded graph map takes all of \(Y'=\dot H^{1-s}\) into \((\mathcal X_p^s)'\). The part of this adjoint represented by elements of \(Z'=\dot H^{-s}\) has domain exactly \(\mathcal D_p^{1-s}\). Indeed testing against arbitrary smooth restrictions is the distributional identity on \(\widetilde X\), and the graph core in F2 proves the converse. In particular every annihilator of the range satisfies \(A^*v=0\) across the faces. The second estimate in (F) gives finite dimension of this space by the same compactness argument. This proves Fredholmness. The supported adjoint graph map into \(Z'\) also has closed range by (F). Its annihilator in \(Z\) consists exactly of the primal kernel by testing against smooth interior tests and using the adjoint graph core. Its index is the negative of the primal one. This distinguishes both uses of spatial duality, including the bounded graph adjoint used in Laurent formulas.

For high imaginary part use ordinary time evolution for the **full** system. Smoothly extend the stationary coefficients across the exit faces, keeping \(dt\) temporal. On a short common slab the extended Cauchy problem and domain of dependence give unique restriction to \(X\) since all future causal directions at each face point strictly out. For instance one can extend the lapse, shift and positive spatial metric to a closed spatial manifold and extend the lower-order rows there. The standard wave energy bound in \(H^s\times H^{s-1}\), using bounded extensions for the input restrictions, is uniform on that slab by uniform hyperbolicity and bounded coefficient derivatives. For systems take a positive bundle norm, use the scalar wave energy componentwise and bound lower-order terms by the energy. Commute spatial derivatives in the Cauchy system and interpolate consecutive integer estimates to obtain this assertion for real \(s\). Iteration with the same constants gives the homogeneous bound
\[
 \|(w(t),\partial_t w(t))\|_{\bar H^s\times\bar H^{s-1}}
 \le C_s e^{c_s t}\|(w(0),\partial_t w(0))\|_{\bar H^s\times\bar H^{s-1}},
 \qquad t\ge0 .
\]
Write \(P=a_2\partial_t^2+a_1\partial_t+a_0\) with \(a_2=-G(dt)I\) invertible, where \(G(dt)=g^{-1}(dt,dt)\). Given \(f\in Y\), take homogeneous data \((0,a_2^{-1}f)\). The zero-past extension solves \(Pw_{\rm ext}=\delta_0 f\). Thus for \(b>c_s\),
\[
 u=\int_0^\infty e^{i\sigma t}w(t)\,dt\in Z,\qquad Au=f .
\]
The equation first holds distributionally and gives graph membership since \(A_p(0)-A\) is first order. Conversely a kernel vector gives the homogeneous wave \(e^{-i\sigma t}u\) in the energy class, contradicting the same bound as \(t\to\infty\) unless it vanishes. This proves invertibility with a common upper threshold, for all real parts. The estimate into \(Z\) is \(O_s((b-c_s)^{-1})\). Passing to the graph norm can cost further powers of \(\langle\sigma\rangle\).

For each fixed \(p\) the pencil is polynomial as a bounded graph-to-target map. Its index is constant, hence zero, on \(b>-\alpha\). Its inverse is meromorphic there with finite-rank principal parts by analytic Fredholm theory. The holomorphic adjoint family uses the reflected variable \(A_p(\bar\zeta)^*\), on \(\Im\zeta<\alpha\). This reflection matters for both the supported graph and the Banach adjoint. At any two orders the inverses agree on smooth data high up by inclusion and uniqueness, hence throughout the common meromorphic region by continuation into the lower-order space. The pole sets and singular orders coincide since a nonzero Laurent coefficient is detected on a dense set of smooth inputs. Each negative coefficient has smooth range, first on smooth inputs by comparison to every higher order and then on all inputs by density and finite rank.

## Lemma F6. Uniformity for varying domains

Use the fixed regular product, trivializations and reference pairing for this comparison. Smooth dependence of all coefficients in these charts, compactness of the parameter block, the uniform strict inequalities and the finite propagation coverings above give common constants in (F), (S), (E) and the finite-time energy bound. They are estimates on the actual graphs. The following argument explains the corresponding local uniformity of inversion, in the spirit of [Hintz–Vasy, Proposition 5.11](https://arxiv.org/pdf/1606.04014#page=56).

**A test that actually distinguishes the graphs.** Fix \(c,a/r_+\) and vary \(x=r_-/r_+\) within the block. In a small chart centered at \(y_0\in(-\epsilon,0)\), \(\theta_0=\pi/2\), take the real phase
\[
 \Phi(y,\theta)=\int_{y_0}^{y}
       \frac{du}{\sqrt{-u(1-u)K_p(1+(c-1)u)}}
       +\int_{\pi/2}^{\theta}\frac{dv}{\sqrt{\Theta_p(v)}} .
\]
This phase is a submersion. For \(d\Phi\) with \(\tau=m=0\), \(D\nu^2=-1,\ L=1\) throughout the chart. At the center of the chart, the changed member \(p'\) instead gives \(2p_{{\rm M},p'}(d\Phi)=1-K_{p'}(r)/K_p(r)\ne0\). Indeed \(\Theta_{p'}(\pi/2)=1\) and \(K=(r-x)(r+1+x+c)/W\) decreases strictly with \(x\) at fixed event \(r,c,a/r_+\). The numerator and denominator have derivatives \(-(1+2x+c)\) and \(1+2x+c\), respectively.

Multiply \((\Phi_+)^{s+1/2}\) by a smooth cutoff equal to one near that point and supported in the chart, and place the result in one smooth frame component. This gives a state in \(\bar H^s\) which fails \(H^{s+1}\) locally. In the coordinate \(\Phi\) the localized one-dimensional power has Fourier leading magnitude \(\Gamma(s+3/2)|\xi|^{-s-3/2}\), obtained by damping the positive half-line integral and then localizing. Thus the \(H^{s+1}\) integral diverges logarithmically, also at half-integer \(s\). Applying \(A_p(0)\) kills the sole twice-differentiated power by the eikonal identity, leaving \(\bar H^{s-1}\). Applying \(A_{p'}(0)\) leaves that second derivative with a smooth coefficient bounded away from zero in a smaller neighborhood, so the result fails \(H^{s-1}\). Hence \(\mathcal X_p^s\) and \(\mathcal X_{p'}^s\) really differ for arbitrarily close members. This state does not contradict (F), which compares each solution to its own residual.

Suppose \((p_j,\sigma_j)\to(p_0,\sigma_0)\) with the limiting pencil invertible. If uniform bounded inversion failed, index zero would give \(u_j\in\mathcal X_{p_j}^s\) with \(\|u_j\|_Z=1\) and \(A_{p_j}(\sigma_j)u_j\to0\) in \(Y\). Extract a subsequence weakly convergent in \(Z\) and strongly convergent in the lower space of (F). Testing in the open slice gives \(A_{p_0}(\sigma_0)u=0\) distributionally for the limit. This identity itself puts \(u\) in the limiting graph. Hence \(u=0\), contradicting (F). The same proof for the supported dual tests across the faces. The graph norm follows by the first-order difference at each fixed \(p_j\). This proves persistence of invertibility and uniform bounds on a neighborhood of a compact pole-free contour.

One also gets strong convergence into the fixed ambient \(Z\) for each fixed input. Approximate the limiting solution by a smooth graph-core element \(w\). The error for the nearby solution is bounded in \(Z\) by a constant times \(\|f-A_{p_j}(\sigma_j)w\|_Y\), whose limit can be made arbitrarily small. For the supported adjoint use its own core. This argument never applies the difference of two moving second-order pencils to a rough solution in the stronger target norm.

For a local finite-dimensional reduction at a singular point, add fixed smooth columns in \(Y\) spanning a complement of the range, and as many smooth test rows on \(Z\) separating the kernel. With a zero finite corner the augmented map is invertible at the center and Fredholm of index zero nearby. The same compactness proof works with the added coordinates, since their closed bounded sets are compact. Thus its inverse has the same strong-continuity property and is holomorphic in frequency. The bottom-right inverse block is a finite matrix. Its invertibility is equivalent to that of the original pencil by block elimination. In fact if the block sends added row data \(d\) to zero with PDE data zero, the associated primal output is a kernel vector whose added rows equal \(d\). Conversely any kernel vector gives such data. Matrix convergence on compact frequency sets is uniform by the preceding sequential argument. This gives a local description of clusters without a choice of continuous individual roots. Uniform inversion on a contour passing through a pole is excluded throughout.

# Two powers of the semiclassical parameter

The conclusion of this section is
\[
 \|u\|_{\bar H^s_h(X)}
 \le C_{s,B_0}h^{-2}\|Q_hu\|_{\bar H^{s-1}_h(X)},\qquad
 Q_h=h^2\widehat P_p(\sigma),\quad h=|\Re\sigma|^{-1},\quad
 -10^{-6}\le\Im\sigma\le B_0 .                                    \tag{H}
\]
Here \(s\ge6\) is real, the upper endpoint is fixed, \(0<h<h_0(s,B_0)\), and time is measured in each member's event units. The parameter and charge angle are unrestricted within the specified block. We use \(p_M\) for the Mino symbol to distinguish it from the background parameter \(p\). The semiclassical norm is the restriction norm with local multiplier \(\langle h\xi\rangle^s\).

We give the local trapping proof because a large *negative* eigenvalue in the imaginary part and a drifting null frame both matter here. It adapts the method of [Dyatlov, §§2–3 and Remark (i) after Theorem 1](https://arxiv.org/pdf/1403.6401#page=14). The trapping result and parameter rule to compare with are [Hintz–Vasy, §4.4, especially (4.29)](https://arxiv.org/pdf/1404.1348#page=36). We use ordinary semiclassical calculus, real principal type propagation, sharp Gårding and compactness of bounded sequences against compactly supported semiclassical tests. The proof below works entirely inside the spacelike exits.

## Lemma H1. Geometry and the two tails

Use the stationary chart and constants of Lemma T4, with \(\tau=\operatorname{sgn}\Re\sigma\) for the real scaled frequency (denoted there by \(\sigma_0\)). The chart parameter called \(\tau\) there is held fixed and will play no role below. The slice includes both complete polar caps. See Lemma F1 for the characteristic flow through the regular extensions. We give details of the estimates determining the compact region used here.

Let \(A_r=r^2+a^2,\ B_r=A_rE-a\Xi m,\ E=\tau+\Omega_0m,\ v=D\nu-\beta B_r\). In the exterior \(D>0\). The integrals \(E,m,\mathcal L\) commute with \(r,\nu\) and one another at fixed frequency. The identity
\[
 p_M=\tfrac12\rho^2 G,\quad
 v^2=B_r^2-D(\mathcal L-2p_M),\qquad
 H_{p_M}v=2r E B_r-D'(\mathcal L-2p_M)/2
\]
holds also at turns by differentiating in full phase space before restriction. With \(\mathcal R=B_r^2-D\mathcal L\), the estimate
\[
 \mathcal R''=8r^2E^2+4EB_r-D''\mathcal L
 \ \ge\ 12E^2-.846|E|\sqrt{\mathcal L}+1.30\mathcal L
 \ \ge\ 11E^2+1.11\mathcal L
\]
uses \(B_r-\rho^2 E=-a(\Xi m-aE\sin^2\theta)\) and the angular square in the symbol. One allowed angular point suffices for every radius. The concavity of \(D\) follows from the factor bounds in Lemma T4, also tested in analysis/wave.cpp, with no division by the BL frequency.

On the trapped set \(\mathcal K\) the radial polynomial has a double zero and \(v=0\). The roots lie in \(.195<y<.805\) and \(.16(c-1)<|\tau|/\sqrt{\mathcal L}<.60(c-1)\) by the double-root calculation in Lemma T4. This puts \(\sqrt{\mathcal L}\) between \(1/.018\) and \(1/.0016\) at \(|\tau|=1\). This gives compactness of all the trapped sets together in the interior at finite momentum. In particular \(\nu=\beta B_r/D\) is bounded there. The temporal covector is nonzero and \(dt_*\) is temporal, so Euler's formula for the full symbol gives \(d_{\rm spatial}p_M\ne0\) on this characteristic set. The lifted time rate has sign \(\varepsilon=\tau\) near the trap. Use \(\varepsilon p_M\) as principal symbol **in this neighborhood**. Elsewhere orient by the actual sign of \(H_Gt_*\), which can differ between components at the same frequency.

The following off-shell choice is useful for controlling commutator errors. Form
\[
 R_e(r)=B_r^2-D(\mathcal L-2e).
\]
Treat \(e\) temporarily as an independent real constant. Solve \(R_e'(r_d)=0\) near the trap and set
\[
 q^2=\int_0^1(1-t)R_e''(r_d+t(r-r_d))\,dt,\qquad
 w_\pm=v\pm(r-r_d)q .
\]
Use the positive root. Convexity, compactness and the implicit function theorem give smooth functions on a common neighborhood, including for varying parameters. Substitute \(e=p_M\) **after** forming these expressions. Since \(e\) is now a first integral and \(H_{p_M}v=R_e'/2\),
\[
 H_{p_M} w_\pm=\pm a_* w_\pm,\qquad
 a_*=q+(r-r_d)\partial_r q,\qquad
 \{w_+,w_-\}|_{\mathcal K}=-2Dq.                               \tag{H1}
\]
Here \(\partial_r\) holds the integrals and \(e\) fixed, and \(\{u,v\}=H_u v\). The extra terms from the \(e\) dependence in the bracket vanish at the intersection by the first identities. Before substitution \(\{v,r_d\}=0,\ \{v,r\}=D\). The bracket and nonvanishing differential of \(p_M\) give independence of the three differentials at the trap, since both \(w\)'s commute there with \(p_M\). This verifies smooth transverse tails even over the angular axes. There is no need to estimate derivatives of long iterates along the trap.

Put \(x=w_\varepsilon,\ y'=w_{-\varepsilon},\ \mathfrak p=\varepsilon p_M\). Thus \(H_{\mathfrak p}x=a_*x,\ H_{\mathfrak p}y'=-a_*y'\). We use nested tubes about \(\mathcal K\), cut out by small bounds on \((x,y',\mathfrak p)\) in a relatively compact neighborhood. Compactness and independence allow the closure of each smaller tube to stay away from the neighborhood boundary. For example take a fixed isolating neighborhood of the simultaneous zero set first, then make the bounds on the three functions small. The construction also works along any sequence converging in parameter space. On the characteristic set in these tubes **the points trapped in the past have \(y'=0\)**. In fact (H1) proves the local claim for rays staying in the tube backwards. A ray coming from the trap cannot reenter after leaving in the expanding direction. Its constants have a double root, the only root in the exterior by convexity, so it travels monotonically away from this root. Equivalently on this ray \(v=\varepsilon(r-r_d)q\) wherever it is in the tube. Thus the transition of a small cutoff in \(y'\) is disjoint from the entire tail of rays trapped in the past.

## Lemma H2. A hypothetical sequence and its incoming size

Failure of uniform (H) would give parameters \(p_j\), \(h_j\to0\), \(\Im\sigma_j\in[-10^{-6},B_0]\) and graph states with
\[
 \|u_j\|_{\bar H^s_{h_j}}=1,\qquad
 \|Q_{h_j}u_j\|_{\bar H^{s-1}_{h_j}}=o(h_j^2).
                                                               \tag{H2}
\]
Pass to limits of parameters, frequency signs and imaginary parts. Suppress \(j\). At each fixed \(h\) graph approximation is available by F2 and F3b. Choose the errors sufficiently small for (H2), allowing the norm to tend to one. All interior localizations below may use bounded restriction extensions, with errors \(O(h^\infty)\) from disjoint microsupports.

By estimate (S) of Lemma F4, \(u=o(h)\) microlocally near spatial fiber infinity on interior substrips, including the horizon sources. At compact fiber elliptic points \(u=o(h^2)\) microlocally by a parametrix. On a fixed compact segment of oriented flow the propagated norm costs \(O(1)\) times its incoming norm plus \(O(h^{-1})\) times the localized residual and an arbitrarily high power of \(h\) times the global norm. This is the propagation estimate in F3a used in (S), now at finite momenta, where all semiclassical orders are equivalent after localization. At each characteristic point off the tail trapped in the past, backward propagation reaches the region of (S) in finite time by the root and collar test in Lemma F1. The finite tube persists for all nearby parameters. Consequently
\[
                    u=o(h)\quad\text{off that tail}              \tag{H3}
\]
on compact subsets of interior phase space. In particular this holds on the \(y'\)-transitions above. This step uses the full spatial infinity estimate. A mere \(o(1)\) incoming bound would be inadequate.

If \(u=o(1)\) microlocally on a neighborhood of the limiting trap, the same finite propagation argument gives \(o(1)\) on every remaining compact part of every required interior substrip, since backward flow along the tail enters that neighborhood. Compactness gives a finite cover after including (S). A partition in phase space then gives \(o(1)\) in interior \(H^s_h\), including the incoming strips of (E). Estimate (E) controls both terminal strips, contradicting (H2). The same argument applies when the trap is empty. Thus in any fixed smaller tube there must be nonvanishing mass along a subsequence.

## Lemma H3. One commutation in the contracting direction

Multiply \(Q_h\) near the trap by \(\varepsilon M\), \(M=\rho^2/2\), with density \(M^{-1}\) times the original spatial density. Conjugate there by a semiclassical order-zero operator \(S\) whose symbol is the positive square root of the metric in (T7) relative to a fixed bundle metric. The construction is smooth on the characteristic set and extends positively to a neighborhood, with bounded derivatives there. Use a microlocal inverse to all orders. Denote the resulting operator by \(L_h\), the state by \(U=Su\). We have \(L_h U=o(h^2)\) microlocally, principal symbol \(\mathfrak p I_{14}\), and
\[
 W=\sigma_h((L_h-L_h^*)/(2ih)),\qquad W\le I_{14},\qquad a_*\ge40
                                                               \tag{H4}
\]
on a small tube. Indeed the trapped bounds in this normalization are \(W\le .425 I_{14}\) and \(a_*>41\). The derivative of the positive symbol along the flow is included in (T8). The sign of the frequency correction in (T9) improves the first bound for positive imaginary parts. The strict margins give (H4) by continuity on any fixed band, including off the characteristic set. The size of an unsigned norm of \(W\) is irrelevant to (H4). All symbols here can vary with \(j\), with convergence in smooth seminorms on compact sets after extracting the above subsequence.

Choose a self-adjoint quantization \(\Theta\) of the real scalar \(y'\) times the identity, cut off in a larger tube. Put \(V_1=\Theta U\). With a real scalar quantization of \(a_*\), (H1) gives microlocally
\[
 [L_h,\Theta]=ih\,\operatorname{Op}_h(a_*)\Theta+O(h^2),\qquad
 (L_h-ih\operatorname{Op}_h(a_*))V_1=O(h^2).                       \tag{H5}
\]
The commutator of the order-\(h\) matrix with the scalar principal symbol contributes only to the remainder. The \(O(h^2)\) has bounded operator norm after division by \(h^2\) and compact microlocalization. There is no unestimated term proportional to distance from the energy shell, by the off-shell construction in H1.

Here is the local estimate from (H5), with the cutoff errors described explicitly. Let \(L'_h=L_h-ih\operatorname{Op}_h(a_*)\) and use as scalar symbol
\[
 d_1=\chi_x(x)\chi_y(y')\chi_p(\mathfrak p)
\]
with smooth even nonnegative cutoffs equal to one on a smaller tube and nonincreasing on the positive half-line. Write \(D_1=\operatorname{Op}_h(d_1)\). The principal symbol of
\(i((L'_h)^*D_1^*D_1-D_1^*D_1 L'_h)/h\)
is \(H_{\mathfrak p} d_1^2+2(W-a_*I)d_1^2\). The \(x\) derivative is nonpositive, the energy derivative zero, and a bounded positive error is allowed on the \(y'\)-transition. Thus this symbol is at most \(-c_1 d_1^2 I+C_1 f^2 I\), \(c_1>0\), where \(f\) is supported off the past-trapped tail and one on the relevant transition. All constants are uniform along the sequence. By (H3), \(\operatorname{Op}_h(f)V_1=o(h)\). Use sharp Gårding on the matrix inequality with a slightly larger localization \(D_2\) equal to one near all these symbols. The remainder is \(O(h)\|D_2V_1\|^2+O(h^\infty)\) by insertion on both sides. Pairing the operator identity costs at most \(2h^{-1}\|D_1 L'_h V_1\|\|D_1 V_1\|\). By (H5) and absorption this gives
\[
                \|D_1 V_1\|^2\le C h^2+C h\|D_2 V_1\|^2 .
\]
Repeat with a larger product cutoff controlling \(D_2\), still inside the region of (H4)–(H5). Since \(V_1\) is bounded, this proves
\[
                       \Theta U=O(h)                              \tag{H6}
\]
on a smaller fixed tube. The two cutoff steps prevent a square-root loss from Gårding. Only one \(h^{-1}\) was paid on the commuted equation and (H3) used one \(h^{-1}\) on the original equation. These estimates converge at the strength in (H2).

## Lemma H4. Incompatible bounds on a positive measure

Localize to a tube where (H6) holds. Pass to a semiclassical measure of \(U\) there. Write \(d\mathsf m\) for the positive matrix measure in a fixed positive bundle metric and \(d\mu=\operatorname{tr}d\mathsf m\). One construction takes subsequential limits of \(\langle\operatorname{Op}_h(a)U,U\rangle\) for a dense set of compactly supported matrix tests, using sharp Gårding for positivity, then uses representation of positive functionals in local frames. Symbols converging smoothly on the test support have the same limits as their limiting symbols by uniform operator bounds. Henceforth \(x,y',W,\mathfrak p\) denote these limits. In particular we need no comparison of a coefficient difference with \(h\) or \(h^2\). The measure is supported on \(\{\mathfrak p=y'=0\}\) there by ellipticity and (H6). Fix this one subsequence throughout. Every open neighborhood of the limiting trap has positive mass for its measure. Otherwise a cutoff equal to one on a still smaller tube would be \(o(1)\) on \(U\), contradicting H2 by ellipticity of \(S\).

First we show that on any sufficiently small inner tube
\[
                  \mu\{|x|\le\delta\}\le C\delta.                \tag{H7}
\]
For a scalar real test \(f\) compactly supported where (H6) holds, pair \(i[\Theta,\operatorname{Op}_h(f)]/h\) with \(U\), quantizing \(f\) self-adjointly. Insert an extra microlocal cutoff on \(\Theta U\) and use (H6) to obtain
\[
 \left|\int H_{y'} f\,d\mu\right|
 \le C\left(\int |f|^2\,d\mu\right)^{1/2}
 \le C'\|f\|_\infty .
\]
The constants are independent of derivatives of \(f\), since the limit was taken first for each fixed test. On a tube the bracket \(H_{y'}x\) has constant sign and magnitude bounded below by (H1), reversing \(x\) if necessary. Let \(\theta\ge0\) be compactly supported there and one on the desired inner tube. Choose bounded smooth increasing \(g\) with \(g'\ge1\) on \([-1,1]\), for instance by integrating a nonnegative compactly supported bump. Use \(f=\theta\,g(x/\delta)\). The term differentiating \(\theta\) has bounded integral. The other is nonnegative and bounds the left side of (H7) divided by a constant times \(\delta\), proving (H7).

Next use the equation for \(U\), pairing \(i(L_h^*A-A L_h)/h\) for a scalar real compactly supported test \(A\) of symbol \(a\). Since the residual is \(o(h^2)\),
\[
 \int H_{\mathfrak p}a\,d\mu
        +2\int a\,\operatorname{tr}(W\,d\mathsf m)=0.              \tag{H8}
\]
The inequality \(\operatorname{tr}(W\,d\mathsf m)\le d\mu\) follows from (H4) and positivity, without a lower bound of comparable size. Take \(a_\delta=\chi(x/\delta)\psi(y',\mathfrak p)\) with \(\chi\) nonnegative, smooth, even, one near zero, decreasing for positive argument until supported in \([-1,1]\), and \(\psi\) a nonnegative cutoff equal to one near zero. As in H1 take this product on the local component about the whole trap, extended by zero. Its support for \(0<\delta\le\delta_0\) lies in the inner tube of (H7). No base localization along the trap is needed. Derivatives of \(\psi\) vanish on the measure. Write \(M(\delta)=\int a_\delta\,d\mu\). This function is differentiable at every positive \(\delta\) in the interval, with \(M'\ge0\). On the support of the measure
\[
                 H_{\mathfrak p}a_\delta
                     =-a_*\delta\partial_\delta a_\delta .
\]
On the same subsequence we have \(M(\delta_0)>0\). Equations (H4) and (H8) give
\[
 40\delta M'(\delta)\le2 M(\delta),\qquad
 M(\delta)\ge M(\delta_0)(\delta/\delta_0)^{1/20}.
\]
The second statement follows by differentiating \(\delta^{-1/20}M(\delta)\), also if \(M\) were to vanish somewhere. This contradicts (H7) as \(\delta\) tends to zero. More generally the same argument needs twice the positive upper bound on the signed imaginary part smaller than the normal rate. It exhibits the half-expansion condition directly.

This rules out (H2) for the actual moving pencils and proves (H). By the index-zero result in Lemma F5 it also proves invertibility in the indicated high-frequency region with \(\Im\sigma>-10^{-6}\). The argument is uniform for each \(B_0\), with no bound claimed on the constants as \(B_0\to\infty\). The upper-half-plane energy inverse separately handles that end.

# Forward expansion, traces and supported test jets

Fix the member \(p\). Use \(t=t_*\), \(A(\zeta)=\widehat P_p(\zeta)\), \(R(\zeta)=A(\zeta)^{-1}\), \(P=a_2\partial_t^2+a_1\partial_t+a_0\). The spatial orders of \(a_j\) are at most \(2-j\), and \(a_2=-g^{-1}(dt,dt)I\) is invertible. In particular \(a_1\) includes all mixed spacetime derivatives with the time derivative placed on the right, and all order-one time terms. Write \(s\ge6\), \(\mathcal X=\mathcal X_p^s,\ Y=\bar H^{s-1}(X)\). The pairing is linear in its first slot. Use the Fourier sign
\[
  \widehat g(\zeta)=\int e^{i\zeta t}g(t)\,dt,\qquad
  g(t)=\frac{1}{2\pi}\int_{\mathbb R+i b} e^{-i\zeta t}\widehat g(\zeta)\,d\zeta .
\]

## Lemma C1. Choosing the two horizontal lines

In event units take \(\alpha=10^{-6}\) and \(0<\gamma<\alpha/2\) with no poles on \(\Im\zeta=-\gamma\). Use Lemmas F5–F6 and (H). A horizontal line \(\Im\zeta=b_+\) above the energy exponent for this order has a bounded inverse into \(\bar H^s\) by the impulse construction. There are no poles higher up. Between the two lines (H) excludes large \(|\Re\zeta|\) by index zero. Thus only a compact rectangle remains and analyticity of the Fredholm pencil gives finitely many poles there. The poles and all negative coefficients on smooth inputs agree across orders by continuation. In particular, increasing \(s\) may move the starting line, with no change in the expansion. No pole-free lower contour common to the entire parameter block is presumed. A chosen one persists locally by (H) and bounded-frequency graph compactness.

Start with smooth \(g\) compact in time and vanishing for \(t\le t_0\) for some \(t_0>0\). Let \(W\) be its forward solution with zero past. Energy bounds give convergence of its transform on the high line and identify it with \(R\widehat g\) there. Integration by parts in \(t\) gives arbitrary inverse powers of \(\langle\Re\zeta\rangle\) for \(\widehat g\) on the closed finite band, in every fixed spatial norm. Estimate (H) gives at most polynomial growth of the inverse into ordinary \(\bar H^s\) there at large real part, since the semiclassical norm controls \(h^s\) times that norm. The graph norm adds at most polynomial factors by \(A(0)-A(\zeta)\). Hence the vertical integrals tend to zero in the graph for fixed \(t\), also after any fixed number of time differentiations with smooth data. Closing **downwards** starting left to right on the top gives
\[
 W(t)= -i\sum_{\sigma}\operatorname*{Res}_{\zeta=\sigma}
               e^{-i\zeta t} R(\zeta)\widehat g(\zeta)
            + W_{-\gamma}(t),                                      \tag{C1}
\]
where the sum is over the poles above the lower line and \(W_{-\gamma}\) is the inverse integral there, left to right.

On that line put \(\lambda=\Re\zeta,\ h_\lambda=\langle\lambda\rangle^{-1}\). At high energy \(h_\lambda\) and \(h\) are comparable, and the factors \(h^{-2}\) and \(h^2\) in (H) cancel. With compact-frequency inversion on the remaining segment this gives
\[
 \langle\lambda\rangle^s
 \|R(\lambda-i\gamma)\widehat g(\lambda-i\gamma)\|_{\bar H^s_{h_\lambda}}
 \le C_{s,\gamma,p}\langle\lambda\rangle^s
                  \|\widehat g(\lambda-i\gamma)\|_{\bar H^{s-1}_{h_\lambda}} .
\]
The right side is bounded by the same expression with \(s\) in the spatial norm. The local Fourier identity
\(\langle\lambda\rangle^{2s}\langle h_\lambda\xi\rangle^{2s}
 =(1+\lambda^2+|\xi|^2)^s\)
and Plancherel give
\[
 \|e^{\gamma t}W_{-\gamma}\|_{\bar H^s(\mathbb R\times X)}
       \le C_{s,\gamma,p}\|e^{\gamma t}g\|_{\bar H^s(\mathbb R\times X)}.       \tag{C2}
\]
For restrictions, one may take a fixed spatial extension bounded simultaneously on \(L^2\) and \(H^j\) up to an integer \(j>s\). Reflection using finitely many dilations matching derivatives at a face gives such an extension. It is uniformly bounded in the scaled norms by the equivalence on the full chart of the \(H^s_h\) norm with the sum of the \(L^2\) and \(h^s H^s\) norms for \(s>0\), interpolation, and taking infima over extensions. Applying the same extension in the Fourier variable and restricting proves the joint norm comparison. The temporal weight has the displayed sign because \(e^{i(\lambda-i\gamma)t}=e^{\gamma t}e^{i\lambda t}\).


## Lemma C2. Paying for the cutoff

Let \(U\) solve \(PU=f\) with smooth coordinate traces \(U(0)=u_0,U_t(0)=u_1\) and smooth compact-time \(f\) on the half-cylinder. Choose \(\chi=0\) through time 1 and \(\chi=1\) after time 2. Use \(W=\chi U\), extended by zero before zero. Its right side is
\[
 g=\chi f+[P,\chi]U,\qquad
 [P,\chi]U=2\chi'a_2 U_t+\chi''a_2 U+\chi'a_1 U .                  \tag{C3}
\]
The commutator maps joint \(H^{s+1}\) into joint \(H^s\) on a fixed slab. To supply the extra order, for an integer \(k\ge6\) use the ordinary wave energy estimate in \(\bar H^{k+1}\times\bar H^k\) on \([0,3]\), with forcing in \(L^1_t\bar H^k(X)\) bounded by the joint \(\bar H^k\) norm. This follows by the same finite slab restriction argument as in Lemma F5 with Duhamel's formula. For \(2\le j\le k+1\),
\[
 \partial_t^j U=a_2^{-1}
    (\partial_t^{j-2} f-a_1\partial_t^{j-1} U-a_0\partial_t^{j-2}U).
\]
Inductively these terms are in \(L^2_t\bar H^{k+1-j}(X)\). The forcing here even has one derivative in reserve. These estimates give the joint \(\bar H^{k+1}\) bound, since the corners admit fixed extensions in both variables. Interpolating the linear slab solution maps between adjacent integers yields
\[
 \|U\|_{\bar H^{s+1}([0,3]\times X)}
 \le C_s\big(\|u_0\|_{\bar H^{s+1}}+\|u_1\|_{\bar H^s}
                      +\|f\|_{\bar H^s([0,3]\times X)}\big).
\]
The finite exponential weight on this slab changes the constants by bounded factors. Thus (C2) controls \(W_{-\gamma}\), and adding back \((1-\chi)U\) on the half-cylinder gives
\[
 \|e^{\gamma t}(U-\mathcal A(d))\|_{\bar H^s([0,\infty)\times X)}
 \le C_{s,\gamma,p}\big(
  \|e^{\gamma t}f\|_{\bar H^s}+\|u_0\|_{\bar H^{s+1}}+\|u_1\|_{\bar H^s}\big).
                                                                  \tag{C4}
\]
Here \(d=(f,u_0,u_1)\) and \(\mathcal A\) is the pole part of (C1) with (C3). In particular all derivatives lost by the commutator were supplied by finite-time evolution. For smooth data (C4) holds at every such order.

## Lemma C3. Identifying the pole map

Let \(H_+\) be the time step at zero. In distributions,
\[
 \partial_t(H_+ U)=H_+ U_t+u_0\delta_0,\qquad
 \partial_t^2(H_+ U)=H_+ U_{tt}+u_1\delta_0+u_0\delta'_0.
\]
Write \(J_0=a_2u_1+a_1u_0,\ J_1=a_2u_0\). Then
\[
 P(H_+U)=H_+f+J_0\delta_0+J_1\delta'_0,\qquad
 F_d(\zeta)=\widehat{H_+ f}(\zeta)+J_0-i\zeta J_1 .                \tag{C5}
\]
This is the transform of the extended *equation*. In particular the velocity is \(\partial_t U(0)\), with no normal conversion. Set \(V=H_+(1-\chi)U\). Its compact time support gives an entire graph-valued transform for smooth data. Consequently
\[
                 F_d=\widehat g+A\widehat V,\qquad
                 R F_d=R\widehat g+\widehat V .
\]
This proves equality of all principal parts regardless of the initial cutoff. A direct \(L^2\) estimate of the polynomial \(J_0-i\zeta J_1\) on the lower line would generally be false.

For a pole \(\sigma\) write \(R_{-j}\) for the coefficient of \((\zeta-\sigma)^{-j}\), \(1\le j\le N\), with missing negative coefficients zero. Put
\[
 b_{\sigma,l}(d)=\sum_{j=0}^{N-l} R_{-l-j}\frac{F_d^{(j)}(\sigma)}{j!},
 \qquad
 \mathcal A(d)(t)=-i\sum_\sigma e^{-i\sigma t}
       \sum_{l=1}^N \frac{(-it)^{l-1}}{(l-1)!} b_{\sigma,l}(d).     \tag{C6}
\]
The first expression multiplies the two series and retains the coefficient of \((\zeta-\sigma)^{-l}\). The second multiplies by the exponential and takes the residue with the sign in (C1). The total jump contribution to each \(b_{\sigma,l}\) is
\[
       R_{-l}(J_0-i\sigma J_1)-iR_{-l-1}J_1.                       \tag{C7}
\]
In particular a multiple pole may detect the derivative of the jump even at frequency zero. The normalization is checked by transforming the zero-past monomial \(t^j e^{-i\sigma t}\), which gives \(i^{j+1}j!/(\zeta-\sigma)^{j+1}\) above the pole. Multiplying back in (C6) returns coefficient one.

Each residue in (C6) solves the homogeneous equation, by passing \(P\) under the small contour integral and using \(A R=I\). Its spatial coefficients are smooth by agreement across orders in Lemma F5. Conversely a finite polynomial mode at the indicated graph order, homogeneous for positive time, has a zero-past transform with just these negative powers. Applying \(A\) gives the entire jump polynomial in \(Y\) by (C5), valid distributionally with coefficients in the graph. Inverting high up and continuing shows its principal part comes from \(R\) on holomorphic data, hence its coefficients are smooth too. This argument includes all chain lengths and avoids estimating an order-one cutoff on the mode at unchanged spatial order.

## Lemma C4. All adjoint jets

Regard the reflected pencil \(A(\bar z)^*\) first as a map \(Y'\to\mathcal X'\), using the conjugate dual convention of the pairing. Its inverse is \(R(\bar z)^*\). Thus \(R_{-k}^*:\mathcal X'\to Y'=\dot H^{1-s}(X)\), where the dot denotes support across both exits in the extended manifold. For \(v\in\mathcal X'\) set
\[
 \psi_{\sigma,l,v}(t)=e^{-i\bar\sigma t}
          \sum_{j=0}^{N-l}\frac{(-it)^j}{j!}R_{-l-j}^*v,
 \qquad
 \lambda_d(\psi)=\int_0^\infty\langle f(t),\psi(t)\rangle\,dt+
       \langle J_0,\psi(0)\rangle-\langle J_1,\partial_t\psi(0)\rangle .
\]
Since the second argument is conjugate linear, its exponential and powers produce \(e^{i\sigma t}(it)^j\). Differentiating at zero gives
\[
 \psi(0)=R_{-l}^*v,\qquad
 \partial_t\psi(0)=-i\bar\sigma R_{-l}^*v-iR_{-l-1}^*v.
\]
It follows from (C7) that \(\langle b_{\sigma,l}(d),v\rangle=\lambda_d(\psi_{\sigma,l,v})\). An arbitrary extension test may meet either exit. Dropping such tests would require an extra uniqueness argument.

More explicitly, \(\psi_{\sigma,l,v}\) is the residue of
\(e^{-izt}R(\bar z)^*(z-\bar\sigma)^{l-1}v\). Multiplication by the reflected pencil gives the homogeneous adjoint equation since the product before residue is holomorphic after removing the exponential in the differential equation. Indeed the formal time adjoint uses \(-\partial_t\), giving precisely \(A(\bar z)^*\) on \(e^{-izt}\). Taking all \(l,v\) spans the residues on arbitrary holomorphic test jets by Taylor expansion. The coefficients lie even in the supported graph of Lemma F2. To see this, compare negative powers of \(A(\bar z)^*R(\bar z)^*=I\). The leading term is a kernel vector. At each subsequent order the image by the constant pencil is a sum of the first and second pencil derivatives on earlier coefficients. These operators have spatial order at most one, so the sum belongs to \(\dot H^{-s}\) on testing against smooth restrictions. The graph identification in Lemma F5 applies. Conversely restriction of the inverse to \(\dot H^{-s}\subset\mathcal X'\) gives the supported graph inverse at regular frequencies. Its Laurent jets suffice already, because smooth spatial tests in this subspace separate the finite-dimensional sum of the ranges of all the primal negative coefficients. Their restrictions onto that sum therefore span its entire dual, and any \(v\) can be replaced there by one such test. This argument does not assign a spatial boundary trace to a general dual distribution.

The rows extend by Cauchy–Schwarz to forcing with \(e^{\gamma t} f\in\bar H^s\), since every time power times \(e^{-(\Im\sigma+\gamma)t}\) is square integrable on the half-line. The trace rows are bounded at the orders of (C4). This also gives a density extension of (C4) if needed. Finally the kernel of all these rows is exactly \(\{\mathcal A(d)=0\}\) by separation and linear independence of exponential polynomials. Any independent list of the tests gives onto rows even on smooth forcing supported in \(1<t<2\) with spatial support allowed up to the exits. Otherwise a combination would vanish there against all tests, and analyticity in time after spatial testing would give the zero combination everywhere. No semisimplicity, frequency labeling in parameter space or mode classification enters this conclusion.

## Lemma C5. Constancy of the total cluster dimension

The dimension of the space of all principal parts inside a fixed pole-free contour is locally constant. Fix a compact enclosing contour avoiding poles at the center. In its interior choose disjoint small closed disks around the finitely many poles. Invertibility holds on the remainder of this compact region for nearby parameters by Lemma F6. On each disk use the augmented pencil there, shrinking the disk if necessary. Write the two inverse identities as
\[
 \begin{pmatrix}A&R_-\\R_+&0\end{pmatrix}^{-1}
  =\begin{pmatrix}E_0&E_+\\ E_-&F_0\end{pmatrix},\qquad
 A^{-1}=E_0-E_+F_0^{-1}E_- .
\]
Here \(R_\pm\) are the fixed columns and rows, and \(F_0\) is a holomorphic finite matrix with uniform convergence on the disk as the parameter tends to its center. The second equality is used where \(F_0\) is invertible. We have \(R_+E_+=I,\ E_-R_-=I\).

At a pole the vector space of principal parts of \(A^{-1}f\) for holomorphic input germs \(f\) is isomorphic to that of \(F_0^{-1}d\) for finite vector germs \(d\). Indeed multiplication by \(E_+\) and passage modulo holomorphic germs is injective by the left inverse, and \(E_-\) is onto germs by its right inverse. The dimension is the vanishing order of \(\det F_0\). To see this, pivot on an entry of least vanishing order over the local one-variable holomorphic ring. It divides every other entry, so invertible row and column operations clear its row and column. Iterate on the remaining block. Diagonal units have no principal part and the inverse of a diagonal zero of order \(j\) contributes \(j\) independent coefficients. The argument principle now fixes the sum of these dimensions across the disk, including collisions. The reflected matrix gives the same dimension for the dual.

The time residue map is injective on the collection of principal parts by independence of exponential polynomials. Arbitrary jets at the finitely many poles can be realized by vector-valued polynomials by finite Hermite interpolation. Thus one may choose a basis at the center by integrating \(e^{-i\zeta t}A^{-1}\) on these circles against fixed polynomial inputs with smooth spatial coefficients, by density in finite-dimensional images. On a bounded time interval the same contour integrals vary continuously in ambient Sobolev norms by strong convergence from Lemma F6 and uniform bounds. This works at each order for smooth inputs. Independence persists by testing against finitely many continuous functionals, and constant total dimension gives spanning. The same construction on the reflected circles uses supported tests in \(\dot H^{-s}\) and strong convergence of the supported inverse into \(\dot H^{1-s}\). These tests suffice by Lemma C4. This conclusion needs no labeling of individual branches.

### Lemma C6. Uniform continuity of the complete row operator

Use a fixed physical time and a compact spatial product as in §2 of the gauge construction. For a real \(r\), let
\[
 X^s_r=e^{-rt}\bar H^s([0,\infty)\times X),\qquad
 Y^s_r=X^s_r\oplus\bar H^{s+1}(X)\oplus\bar H^s(X).
\]
Choose a contour enclosing a cluster strictly above \(\Im\zeta=-r\), with its entire closed interior in the Fredholm region and strictly above this line. Suppose its boundary is regular at the center. For nearby \(p\) there are \(k\) rows spanning the tests of this cluster, depending continuously in **operator norm** on \(Y^6_r\), where \(k\) is the total dimension in C5. This includes the terms containing the two initial traces.

**Proof.** Fix the pairing once. With the reflected contour positively oriented and \(\mathcal R_p(z)=A_p(\bar z)^{-*}\) denoting the supported graph inverse, form
\[
 \psi_{p,i}(t)=(2\pi i)^{-1}
   \int_{\overline{\Gamma}} e^{-izt}\mathcal R_p(z) d_i(z)\,dz .
\]
Here \(\overline{\Gamma}\) denotes the reoriented reflection and \(d_i\) are the fixed smooth supported polynomial tests of C5. The contour may be a disjoint union. At \(s=6\) the inputs vary continuously in \(\dot H^{-6}\). On a regular compact arc Lemma F6 gives uniform operator bounds into \(\dot H^{-5}\) and strong continuity on each fixed input. Thus
\[
 \epsilon_i(p)=\sup_{z\in\overline\Gamma}
   \|(\mathcal R_p(z)-\mathcal R_{p_0}(z))d_i(z)\|_{\dot H^{-5}}\to0 .
\]
Otherwise take a maximizing subsequence tending to \(z_\infty\), replace \(d_i(z)\) by \(d_i(z_\infty)\) at cost \(o(1)\), and apply joint strong continuity twice. With \(\eta=\inf_{\zeta\in\Gamma}(\Im\zeta+r)>0\) the differences of \(\psi,\partial_t\psi\) have norms at most \(C\epsilon_i(p)e^{(r-\eta)t}\). Their own norms have the same bound with \(\epsilon_i\) replaced by a constant. For the integral against the forcing use Cauchy–Schwarz with \(\|e^{-\eta t}\|_2=(2\eta)^{-1/2}\). For the two traces, \(a_{2,p}\) and \(a_{1,p}\) have orders zero and at most one with coefficients continuous in all smooth norms. Thus \(J_0,J_1\) depend continuously as bounded maps into \(\bar H^5\), with room to spare. The pairing formula of Lemma C4 gives the claimed operator-norm continuity. Independence persists by evaluation on finitely many of the slab tests of C4. Constancy of dimension gives spanning. This uses no comparison of the operator domains as subspaces of one graph. For a conjugation-invariant collection, take real and imaginary parts and choose a real basis at the center by the same evaluation argument. \(\square\)

### Lemma C7. Criterion exactly on the line

Suppose \(s\ge6\) and a horizontal line \(\Im\zeta=-r\) is regular, within the high-energy strip, with finite \(r\) of either sign. Then the unmodified stationary forward solution \(v\) with data \(a\in Y^s_r\) belongs to \(X^s_r\) if and only if all rows for the open region \(\Im\zeta>-r\) vanish. In this case
\[
                        |v|_{s,r}\le C_s\|a\|_{s,r}.
\]
The bound and the assertion persist on a common parameter patch for any fixed finite list of such lines and every \(s\). The constants can depend on \(s\).

**Proof.** At \(s=6\), the upper energy bound leaves a finite height \(b_+\) and the uniform high-energy estimate leaves a compact rectangle for all poles above the line. Apply F6 to its regular complement outside small disjoint closed disks around the center poles, with the closures above the line. This proves persistence of the decomposition. Lemma F5 identifies the poles and singular orders at every higher order. For fixed \(s\) compactness at this order bounds the resolvent on the low-frequency segment of the line after taking the closure of a smaller patch. The high-frequency bound beyond an \(s\)-dependent cutoff is uniform there by H4. Uniformity of the **patch** therefore requires no intersection of countably many open sets. In C1 one can start higher for each high order. These arguments work verbatim for a growing final weight by taking the upper line higher than \(-r\).

Smooth compact-time data are dense in \(Y^s_r\). To see this even at the initial edge, extend \(e^{rt}f\) across the faces, approximate in full \(H^s\), restrict, and undo the weight. Apply C1–C4 to the approximating sequence. Local energy gives convergence of forward solutions on every compact slab at least distributionally. The cutoff forcing (C3) converges in \(X^s_r\) after zero extension across the vanishing interval by the finite-slab estimate in C2. Thus the remainder converges in \(X^s_r\) by (C2) and the initial-slab bound. The residue coefficients converge as well. In detail the data jets in (C6) are continuous at points strictly above the line by Cauchy–Schwarz with \(t^m e^{-(r+\Im\sigma)t}\) and the trace bounds. Consequently on the half-cylinder the limiting solution is the sum of that remainder and exactly the polynomial modes of (C6). No assertion of a pointwise transform on the line is needed. Vanishing of all rows kills that sum by C4 and proves sufficiency, with the bound from (C4). Conversely, a pole sum lying in \(X^s_r\) has a holomorphic transform in \(\Im\zeta>-r\) by Cauchy–Schwarz on smaller half-planes, whereas its transform high up is exactly the sum of the principal parts. Holomorphic continuation forces every principal part to vanish. \(\square\)

In particular, at one center we may take \(0<\alpha<10^{-7}\) in reference time so small that every pole with \(-2\alpha\le\Im\zeta\le2\alpha\) lies on the real axis. This choice uses finiteness and supplies no numerical lower bound on \(\alpha\). For all sufficiently nearby members the three lines at \(\Im\zeta=\alpha/2,-\alpha/2,-\alpha\) are regular, and the last two enclose no poles between them. The real-axis cluster is allowed to move to either side of the real axis within the two inner lines. All poles above the bottom line are counted, including those far above \(\alpha/2\).

### Lemma C8. A smooth polynomial mode cannot hide in a future collar

For any stationary wave system with the same scalar principal symbol and smooth lower orders, a smooth solution of polynomial-exponential time dependence which vanishes on the open exterior vanishes across both closed collars. The same holds for a finite sum of such terms. This assertion concerns the extended product with fixed positive collar widths.

**Proof.** In either collar let \(s\) be outward radial distance in the coordinate \(r\), measured from the horizon. For each future causal vector rescaled so \(dt=1\), one has \(\dot s\ge c s\) on the closed collar for some \(c>0\). In fact write the inverse metric as the positive factor \(a_2=-g^{-1}(dt,dt)\) times the inverse form \(-(\partial_t+X)^2+H^{ij}\partial_i\partial_j\), \(H>0\). The minimum of the \(s\) speed is \(X^s-\sqrt{H^{ss}}\). At the horizon \(X^s>0\), and in the collar including the horizon,
\[
 X^s-\sqrt{H^{ss}}
 =\frac{-g^{-1}(ds,ds)}{a_2(X^s+\sqrt{H^{ss}})} .
\]
The numerator has a simple zero and is positive inside the collar by the factorization of \(D\). Compactness proves the inequality. A backward causal curve from the exterior cannot enter a collar, by the same sign at each horizon or by uniqueness for the scalar comparison inequality for the positive part of \(s\). Thus the section at time \(-T\) of the causal past of any point at time 0 is contained in the exterior together with collar layers \(0\le s\le C e^{-cT}\). If working on a half-cylinder extend the polynomial modes to all real \(t\) by their formula. The equation extends by analyticity in \(t\).

At time \(-T\) keep the data only in the exterior and in slightly enlarged such layers by a smooth cutoff, with derivatives of order \(j\) bounded by \(C_j e^{jcT}\). The original exterior vanishing implies infinite-order vanishing of every spatial coefficient at the two horizons, either by independence of exponential polynomials or by taking derivatives from the exterior. For every integer \(N\) the resulting cut data have \(H^6\oplus H^5\) norm at most \(C_N(1+T)^m e^{(C'+6c-Nc)T}\) for fixed \(m,C'\). Domain of dependence gives the same solution at time 0 as the original data. The energy inequality of F5 from \(-T\) to 0 costs \(C e^{c_6T}\). Choose \(N\) larger than \((C'+6c+c_6+1)/c\) and let \(T\to\infty\). Sobolev embedding gives vanishing at every point. Arbitrary time translation yields the claim. \(\square\)

# Radiative mode stability on the near-Nariai finite-spin dyonic block

**Theorem R (radiative mode stability).** Normalize lengths by the event horizon radius. Let
\[
  x=r_-/r_+\in[.21,.22],\qquad c=r_c/r_+\in[1.01,1.03],\qquad
  a=a_{\rm phys}/r_+\in[.20,.21].
\]
Both charges are allowed, in any proportion. For each integer \(m\), either \(s=\pm1\) and each Boyer–Lindquist frequency \(\Im\omega\ge0\), the angular operator of Lemma R.4 with its maximal square-integrable domain and the radial system (S1) with future smooth divided germs have **no nonzero joint solution**. For a smooth solution of the linearized source-free Einstein–Maxwell equations of the form
\(e^{-i\sigma_p t_*}\sum_{k=0}^N t_*^k u_k\) with \(\Im\sigma_p\ge0\),
all the Maxwell-adapted radiative components of Lemma R.1 vanish, including on the extensions through both future horizons. The statement includes the conjugate systems for complex perturbations. Its conclusion concerns radiation. At zero frequency infinitesimal parameter changes are among the nonradiative perturbations. Classification of that kernel and analysis of any gauge-fixed operator are separate questions.

[Hintz](https://arxiv.org/abs/2609.33661) introduced the matrix integrating factor for the asymptotically flat coupled problem. [Yoshida](https://arxiv.org/abs/2610.20500) extended the separation to de Sitter and treated real angular completeness and future conditions. [Zhao](https://arxiv.org/abs/2610.22274) gave algebraic separation for both cosmological signs, including complex frequencies and endpoint weights. We use this separation method. The calculations below supply the change of variables, both signs, the required physical domains at complex frequency, and a computer-assisted exclusion proof. The included coefficient table is used as a finite polynomial witness. No theorem about its construction or about previously computed intervals is assumed.

All terminating decimals in estimates are rational. Event-unit constants throughout the chapter are
\[
\begin{gathered}
 \delta=c-1,\quad d_0=1+x+c,\quad h=(1+x+x^2+cd_0+a^2)^{-1},\quad
 q=Q^2=hxcd_0-a^2,\quad M=h(1+x)(x+c)(1+c)/2,\quad \Xi=1+ha^2,\\
 b_g=M^2-q(1-ha^2),\quad k=\sqrt{b_g^2+4ha^2q^2},\quad
 e=2qa^2/(k+b_g),\quad A_r=r^2+a^2,\quad P_r=r^2-e,\\
 K(r)=h(r-x)(r+d_0),\quad t=(r-1)/\delta,\quad \widehat D=t(1-t)K,\quad
 U=(Me-qr)/(QP_r),\quad T=3M/(2Q)+3U,\\
 R=(1+c)/2,\quad \Omega=a\Xi/A_R,\quad
 \omega=m\Omega+\delta\sigma,\quad Z=(a^2+e)\omega-a\Xi m .
\end{gathered}
\]
Here \(Q>0\) denotes the total numerator in event units, \(e\) is auxiliary and \(\sigma\) is a **detuning**. The cosmological constant equals \(3h\) in these units. The displayed parameters follow by expanding
\[
 D=(r^2+a^2)(1-hr^2)-2Mr+q
   =h(r-x)(r+d_0)(r-1)(c-r)=\delta^2\widehat D .
\]
The entire argument in the scaled variable \(t\) keeps the two endpoint **labels** distinct even at \(\delta=0\). The limiting ODE is defined by coefficient limits. Theorem R concerns strictly positive \(\delta\). Physical extensions may use \(-.01\le t\le 1.01\) or smaller collars.

## Lemma R.1. Duality and the adapted null frame

The radiative components constructed below are independent of infinitesimal frame choices and vanish on Lie variations. To prove this, use signature \((-+++)\) and the orientation of \(dt_{\rm BL}\wedge dr\wedge\sin\theta\,d\theta\wedge d\phi_{\rm BL}\). In the open exterior put \(v=\cos\theta,\ \Sigma=r^2+a^2v^2,\ B=(1-v^2)(1+ha^2v^2)\),
\[
 \vartheta_1=dt_{\rm BL}-a(1-v^2)d\phi_{\rm BL}/\Xi,\qquad
 \vartheta_2=A_r d\phi_{\rm BL}/\Xi-a\,dt_{\rm BL}.
\]
The background metric and Maxwell form are
\[
 g=-D\vartheta_1^2/\Sigma+\Sigma\,dr^2/D+\Sigma\,dv^2/B+B\vartheta_2^2/\Sigma,
 \quad F=Q_e F_e+Q_m *F_e,\quad F_e=d(-r\vartheta_1/\Sigma).
\]
Indeed \(F_e=[(r^2-a^2v^2)dr\wedge\vartheta_1-2arv\,dv\wedge\vartheta_2]/\Sigma^2\).
The orthonormal coframe from the four squares gives
\(*(dr\wedge\vartheta_1)=-dv\wedge\vartheta_2\), so \(*^2=-1\) on their span. We use the equations \(\operatorname{Ric}=3h g+2(F_{i k}F_j{}^k-\tfrac14 g_{ij}F_{kl}F^{kl}),\ dF=d(*F)=0\), and their linearization.

Write \((b,\alpha)\) for the ten metric and four potential components. Set \(f_1=d\alpha\) locally, or take an arbitrary closed variation \(f_1\) directly and work modulo \(\epsilon^2\) with \(g+\epsilon b,F+\epsilon f_1\). The linearized equations say these satisfy the Einstein and current equations in this ring. Closure holds identically. Use constant event units of the reference throughout with \(L=r_+\) (metric divided by \(L^2\), Maxwell form by \(L\), lengths by \(L\)). Write \(h=L^2\Lambda/3\). If the two dimensionless background numerators are \(Q_e,Q_m\), set
\[
 Q=\sqrt{Q_e^2+Q_m^2},\qquad C=Q_e/Q,\qquad S=-Q_m/Q.
\]
Apply the constant rotation \(F\mapsto C F+S*F\) to the **whole** pair. By the two Hodge identities above this gives electric numerator \(Q>0\). At order one the new two-form coefficient is
\[
 f=C f_1+S*\left(f_1+\tfrac12\operatorname{tr}_g b\,F-b^\sharp\!\cdot F\right),
 \quad (b^\sharp\!\cdot F)_{ij}=b_i{}^kF_{kj}+b_j{}^kF_{ik}.
\]
This follows by differentiating the density and the two inverse metrics. In an oriented orthonormal frame \(*^2=-1\), the Maxwell stresses of \(F,*F\) agree and their polarized mixed stress vanishes (see the stressRotation routine). These are algebraic tensor identities, so apply also in the dual numbers by choosing a frame to first order. Closure of both forms rotates linearly. This rotation preserves Lie variations by naturality. It need not preserve exactness of the two-form variation, which is not required in the next steps.

Use tetrad indices \(0,1,2,3=l,n,m_N,\bar m_N\) with Gram matrix \(G_{01}=-1,G_{23}=1\) and symmetric partners only. An overbar on a frame expression interchanges 2 and 3 and conjugates the background. For complex variations extend *both* systems complex linearly. Let the now electric reference have \(F_{01}=u+v,F_{32}=u-v\), all mixed entries between the two planes zero. Below \(uv\ne0\). Since the stress endomorphism has distinct eigenvalues on these two planes, the planes and their null lines are unchanged under the above duality rotation, also at first order. To keep this form to first order take
\[
 d_{ij}=f_{ij}-\tfrac12(b^\sharp\!\cdot F)_{ij},\qquad
 (Z_{02},Z_{03},Z_{12},Z_{13})=
 \left(-\frac{d_{02}}{2u},-\frac{d_{03}}{2v},
         \frac{d_{12}}{2v},\frac{d_{13}}{2u}\right).
\]
Complete \(Z\) by skewness with \(Z_{01}=Z_{23}=0\), and set \(\dot e_i=(Z_{ij}-b_{ij}/2)G^{jk}e_k\). Substitution gives zero Gram variation and all four mixed Maxwell entries zero. The only other choices differ by an infinitesimal boost and transverse spin. This construction is local in smooth frames and uses the physical perturbation of the field at the same point.

Take \(\Gamma_{ijk}=g(e_i,\nabla_{e_k}e_j)\) in the moving tetrad, and \(R_{ijkl}=g(e_i,R(e_k,e_l)e_j)\) with curvature the commutator minus the bracket term. Let \(W\) be its Weyl part. The four outputs before scalar rescaling are the \(\epsilon\)-coefficients of
\[
 (P_0,P_1,\kappa,\sigma_N)=(W_{0202},W_{0102},-\Gamma_{200},-\Gamma_{202}).
\]
Compute the other sector with all frame indices permuted by \((01)(23)\). In particular its optical components are \((-\nu,-\lambda_N)\) in the notation below. These prescriptions include all frame variations. For example compute the connection in coordinates by adding
\(\epsilon g^{ad}(\nabla_i b_{jd}+\nabla_j b_{id}-\nabla_d b_{ij})/2\) to \(\Gamma^a_{ij}\), then evaluate on the moving legs, differentiating them too. In the curvature variation take the covariant curl of the connection variation, varying the lowering metric and all four arguments as well. This gives a linear differential map of the original fourteen variables, of order at most two. The four backgrounds vanish. Spin and boost act homogeneously on these components, including the optical ones since a derivative of the rescaling of \(l\) pairs to zero with \(m_N\). Thus the first variations are independent of the residual infinitesimal frame choices. For Lie variations the pulled-back frame shows they vanish.

## Lemma R.2. The four first-order contractions

In the adapted frame the four equations (R1) below follow from the Bianchi identity, the definition of curvature and closure of the Maxwell forms. Their conjugates and the two primed systems follow by the same calculation.

Write \(D_i=e_i\) on scalars. The following table specifies the connection. Rows give increasing last index. The complementary entries follow by conjugation or skewness.
\[
 \Gamma_{20\cdot}=(-\kappa,-\tau,-\sigma_N,-\rho),\qquad
 \Gamma_{31\cdot}=(\pi,\nu,\mu,\lambda_N),
\]
\[
 \Gamma_{01\cdot}=w+\tilde w,\qquad \Gamma_{23\cdot}=\tilde w-w,\qquad
 w=(\varepsilon,\gamma,\beta,\alpha_N),\quad
 \tilde w=(\bar\varepsilon,\bar\gamma,\bar\alpha_N,\bar\beta).
\]
Use \(P_2=W_{0231},P_3=W_{0131},P_4=W_{1313}\). Put \(\Phi=2uv\), with \(u,v\) here including their first variations. The Ricci tensor is \(3h G+2\Phi L_0\) with \((L_0)_{01}=(L_0)_{23}=1\) and symmetric partners. In the dual coframe the two complex Maxwell parts are \(u(e^{01}-e^{23}),v(e^{01}+e^{23})\). They are separately closed since they have opposite Hodge eigenvalues. Expanding closure using \([e_i,e_j]^k=G^{ka}(\Gamma_{aji}-\Gamma_{aij})\) gives
\[
 (D_i u)/(2u)=y_i=(\rho,-\mu,\tau,-\pi)_i.
\]
Indeed substitution cancels the four three-form slots, and wedging a one-form with \(e^{01}-e^{23}\) is invertible. Therefore \(\mathcal H=D_2\rho-D_0\tau-y([e_2,e_0])=0\), requiring no global logarithm.

Here are the exact contractions. Define
\[
 B_{jkl}=\nabla^iR_{ijkl}-\nabla_k\operatorname{Ric}_{jl}+\nabla_l\operatorname{Ric}_{jk},
\quad
 I_{kl}=D_k\Gamma_{20l}-D_l\Gamma_{20k}
   +\Gamma_{2ak}\Gamma^a{}_{0l}-\Gamma_{2al}\Gamma^a{}_{0k}
   -\Gamma_{20a}[e_k,e_l]^a-R_{20kl}.
\]
The four rows \(-B_{002},-B_{202},-I_{02}, I_{01}-I_{23}-\mathcal H\) vanish. They expand to
\[
\begin{aligned}
 &(D_3-4\alpha_N+\pi)P_0-(D_0-4\rho-2\varepsilon)P_1-(3P_2-2\Phi)\kappa,\\
 &(D_1-4\gamma+\mu)P_0-(D_2-4\tau-2\beta)P_1-(3P_2+2\Phi)\sigma_N,\\
 &(D_0-\rho-\bar\rho-3\varepsilon+\bar\varepsilon)\sigma_N
 -(D_2-\tau+\bar\pi-\bar\alpha_N-3\beta)\kappa-P_0,\\
 &(D_1-3\gamma-\bar\gamma-2\mu+\bar\mu)\kappa
 -(D_3-3\alpha_N+\bar\beta-\bar\tau-2\pi)\sigma_N+2P_1 .
\end{aligned}                                                    \tag{R1}
\]
For a reproducible expansion take the symmetric Weyl matrix on pairs \((01,02,03,12,13,23)\), where \(a_j=P_j,b_j=\bar P_j\). Its upper triangle is
\[
\begin{pmatrix}
 a_2+b_2&a_1&b_1&-b_3&-a_3&b_2-a_2\\
 &a_0&0&0&-a_2&-a_1\\
 &&b_0&-b_2&0&b_1\\
 &&&b_4&0&-b_3\\
 &&&&a_4&a_3\\
 &&&&&a_2+b_2
\end{pmatrix}.
\]
Extend by skewness within each pair. The algebraic Bianchi identity follows from the one four-distinct-index relation \(W_{0123}+W_{0231}+W_{0312}=0\). Traces vanish by \(G^{i j}=\epsilon_i\mathbf 1_{j=i\mathbin{\rm xor}1},\ \epsilon=(-1,-1,1,1)\). The entries recover ten independent coordinates, the dimension of algebraic Weyl tensors (twenty curvature entries less ten symmetric Ricci entries). Add
\(G_{ik}S_{jl}-G_{jk}S_{il}-G_{il}S_{jk}+G_{jl}S_{ik}\)
with \(S=(\operatorname{Ric}-2h G)/2\), since the scalar curvature is \(12h\). For each \(B\) take the sum of \(\epsilon_i\nabla_{i\mathbin{\rm xor}1}R_{ijkl}\) and the two Ricci terms. Expand \(\nabla_p\) by applying \(D_p\) to the scalar entry and subtracting \(\sum_b \Gamma^b{}_{a p}\) times the entry with index \(a\) replaced by \(b\), once per slot. The two \(I\) rows instead use the connection table directly and \([e_p,e_q]^b=\Gamma^b{}_{q p}-\Gamma^b{}_{p q}\). These sums minus (R1) are identically zero as polynomials with independent directional derivative symbols, as verified in the `formal` routine of `modes/radiation.cpp`. This test includes the Ricci trace, the Maxwell closure slots, and the frame variation. Replacing all legs by the primed tetrad is the identical contraction with permuted entries.

## Lemma R.3. Principal frame and the Fourier convention

In the principal frame the only nonzero coefficients entering the linearization are the background coefficients listed here. In this lemma and R.4 alone \(x\) in the angular formulas means \(\cos\theta\), \(l\) is a complex scalar, \(K\) without argument denotes the signed Fourier numerator, and \(Z\) in the separating matrix denotes an angular factor. We restore the opening notation in the scaled equations.

On the ordinary BL chart let
\[
 q=Q^2,\quad f=r+iax,\quad l=r-iax,\quad R_2=fl,\quad A=r^2+a^2,
 \quad \Xi=1+ha^2,\quad D=A(1-hr^2)-2Mr+q,
\]
\[
 G_\theta=\sqrt{1+ha^2x^2},\qquad V=\sin\theta\,G_\theta,\qquad B=V^2,\qquad H=\sqrt D .
\]
Here \(f,l\) denote scalars only. Primes on \(D,B\) differentiate in \(r,x\), respectively. In coordinates \((t_{BL},r,x,\phi_{BL})\) the reference legs are
\[
 e_0=(A/D,1,0,a\Xi/D),\quad e_1=(A,-D,0,a\Xi)/(2R_2),\quad
 e_2=(ia(1-x^2)/V,0,-V,i\Xi/V)/(\sqrt2 f),\quad e_3=\bar e_2.
\]
The frame satisfies
\[
 u=Q/(2l^2),\quad v=Q/(2f^2),\quad \Phi=q/(2R_2^2),\qquad
 P_2=(q-Mf)/(fl^3),
\]
\[
 \rho=-1/l,\quad \mu=-D/(2fl^2),\quad \gamma=\mu+D'/(4R_2),
 \quad \beta=-B'/(4\sqrt2 Vf),\quad
 \pi=ia V/(\sqrt2 l^2),\quad \tau=-ia V/(\sqrt2 R_2),\quad
 \alpha_N=\pi-\bar\beta .
\]
All other spin coefficients in the table vanish, as do \(P_0,P_1,P_3,P_4\). To check, contract the metric and \(d[-Qr(dt_{BL}-a(1-x^2)d\phi_{BL}/\Xi)/R_2]\) against the legs, then verify torsion and use the curvature formula defining \(I\) with arbitrary first pair. See the chart routine through priming. The primed background replaces
\[
 (\rho,\mu,\varepsilon,\gamma,\alpha_N,\beta,\tau,\pi)
 \mapsto(-\mu,-\rho,-\gamma,0,-\beta,-\alpha_N,-\pi,-\tau)
\]
with unchanged \(P_2,\Phi\). In (R1) taking the coefficient of \(\epsilon\) therefore replaces just \((P_0,P_1,\kappa,\sigma_N)\) by their variations, using these background coefficients. No derivative of a nonzero Coulomb component has been discarded.

In regular coordinates take any constant angular velocity \(\omega_0\) and a smooth radial shift \(\beta\) with \(\beta(1)=1,\ \beta(c)=-1\). Take
\(dt_* = dt_{\rm BL}+\beta A_r\,dr/D\),
\(d\phi_* = d\phi_{\rm BL}+\beta a\Xi\,dr/D-\omega_0dt_*\).
These shift the BL frequency to \(\omega=\sigma_p+m\omega_0\) for azimuth \(m\) and regular frequency \(\sigma_p\), using the convention \(e^{-i\omega t_{\rm BL}+im\phi_{\rm BL}}\). For a different unit of regular time, first rescale \(\sigma_p\) by the positive conversion to event units. Since \(\omega_0,\Omega\) are real, the signs of \(\Im\sigma_p,\Im\omega,\Im\sigma\) agree. Conjugate fields use \((-\bar\omega,-m)\).

Extract the largest surviving polynomial degree of a given Fourier radiation sector in *regular* time first. Its coefficient solves the pure-frequency equations since the stationary differential system preserves the polynomial filtration. Lower coefficients may mix under the BL time change, but this top coefficient acquires only the spatial Fourier phase computed below. If every top coefficient vanishes, descend or equivalently choose the actual highest nonzero one. This order of operations prevents spurious logarithms.

## Lemma R.4. The separating matrix

At fixed Fourier pair the two signed radiative systems are equivalent, wherever \(DV\ne0\), to (R3) with the full angular differential expression \(\mathcal A\) specified below.

Fix the Fourier pair. Let \(s=+1\) for the original frame and \(-1\) for the primed one. Define \(w=(p,j,k_N,d)^t\) by setting the ordered four variations from R.1 equal to
\[
 \begin{cases}
 (p,j/(\sqrt2 l),\sqrt2 l^2 k_N,l^2d/f),&s=1,\\
 (D^2p/l^4,-\sqrt2 D j/l^3,\sqrt2 D^2 k_N/R_2,-2Dd/l),&s=-1 .
 \end{cases}
\]
Put \(\partial=G_\theta\partial_\theta=-V\partial_x\),
\(K=s(a\Xi m-A\omega),\,W=s(\Xi m-a(1-x^2)\omega)\). With
\[
 L=W/V-B'/V-3iaV/l,\quad N=-W/V+B'/(2V)+3iaV/l,\quad
 d_0=iK/D+3/l,\quad b=-iK/D+2D'/D-3/l,
 \quad F_c=3(M-q/f),\quad G_c=ql/f^2
\]
direct substitution into (R1) yields
\[
 w_r=
 \begin{pmatrix}
 [2(F_c-G_c)d-\partial j-Nj]/D-bp\\
 \partial p+Lp+2(F_c+G_c)k_N-d_0j\\
 [2fj/l^2-\partial d-Ld]/D-bk_N\\
 fp/l^2+\partial k_N+Nk_N-d_0 d
 \end{pmatrix}.                                               \tag{R2}
\]
In this substitution the Fourier factor in each **actual** leg is \(i(m e_i^\phi-\omega e_i^t)\) in both cases. The signs in \(K,W\) arise from the frame change. The coefficient of the four radial derivatives in (R1) is a permutation of the nonzero \(e_0^r,e_1^r\) with the indicated rescalings. Therefore checking (R1) on the right side of (R2) with independent \(w,\partial w\) proves equality of the systems.

For \(n=\pm1\), an index **within** the fixed sector, set
\[
 T_nw=\binom{p+ni j/H}{-2Q(k_N+ni d/H)},\qquad C_n=D^{5/4}V^{1/2}T_n w.
\]
Let \(\sigma_j\) be the standard Pauli matrices. Define
\[
 A_0=\begin{pmatrix}0&-iQl/f^2\\ iQf/l^2&0\end{pmatrix},\quad
 b_0=-W/V+3B'/(4V)+3ia V/l,\qquad
 B_0=i\begin{pmatrix}b_0&F_c/Q\\3Qf/l^2&-b_0\end{pmatrix},\qquad
 C_0=iK/H+3H/l-3D'/(4H).
\]
Using \(H_r=D'/(2H),\,\partial V=-B'/2\), (R2) gives
\[
 (H\partial_r-in\partial) C_n=nA_0 C_n+(C_0 I-n B_0) C_{-n}.
\]
In particular the derivative on the common weight contributes \(5D'/(4H)+in B'/(4V)\) and on the two \(1/H\) terms contributes the extra \(-D'/(2H)\).

Use the opening definitions of \(k,e,U,T\), so
\[
 \eta=e/a^2,\quad k=q/\eta+h a^2 q\eta,\quad
 \eta M^2=q(1+\eta)(1-ha^2\eta),\quad
 P=r^2-e,\quad Z=a^2(x^2+\eta),\quad \nu_r=Mr-q.
\]
Here \(Z\) denotes an angular factor. Write \(z=s[(a^2+e)\omega-a\Xi m]/a\) for the signed frequency combination. Define
\[
 X_n=\begin{pmatrix}
 (iMaPx-\nu_r Z)/f&iQ(aVP-n ZH)/f\\
 -iQ(aVP+n ZH)/l&(iMaPx+\nu_r Z)/l
 \end{pmatrix},\qquad z_n=n\sqrt{P Z}\,X_n^{-1} C_n .
\]
Then \(\det X_n=-kP Z\), strictly negative even in the limits at a horizon or pole. Put
\[
\begin{aligned}
 r_0&=3D'/(4H)-3rH/P-iK/H+2iaqHz/(kP),&
 r_1&=iT+2a Q\nu_r z/(kP),\\
 t_0&=3B'/(4V)-W/V-(3Vx+2qVz/k)/(x^2+\eta),&
 t_1&=[3M(x^2-\eta)/(2Q)+2MQxz/k]/(x^2+\eta),\\
 U&=(Me-qr)/(QP),\qquad T=3M/(2Q)+3U,&
 H_t&=M\eta/[Q(x^2+\eta)] .
\end{aligned}
\]
For \(J=i\sigma_2\) let
\[
 C^+=r_0 I+i(r_1\sigma_2+t_1\sigma_1+t_0\sigma_3),\quad
 C^-=\operatorname{adj}C^+,\qquad
 \mathcal A=-J\partial+t_0\sigma_1-t_1\sigma_3+H_t I .
\]
Two identities give the change of frame, with \(C^n=C^\pm\) according to \(n\),
\[
\begin{aligned}
 (H\partial_r-in\partial)X_n
   &=(Hr/P+in V a^2x/Z)X_n+n A_0 X_n+n(U+H_t) X_n\sigma_2,\\
 (C_0 I-nB_0) X_{-n}&=-X_n C^n .
\end{aligned}
\]
The scalar term in the first identity is the logarithmic derivative of \(\sqrt{P Z}\). The second identity uses the *same* square-root branch in every occurrence. The chart routine checks both for each \(n,s\) by clearing denominators and reducing by
\[
 i^2+1,\quad (\sqrt2)^2-2,\quad H^2-D,\quad V^2-B,\quad
 \eta M^2-q(1+\eta)(1-ha^2\eta).
\]
Denominators before reduction are products of nonzero factors on the open chart. These checks are polynomial identities in the frequency symbols, without any reality hypothesis.

Hence \((H\partial_r-in\partial)z_n+n(U+H_t)\sigma_2 z_n=C^n z_{-n}\). Define the two angular columns
\[
 U_1=z_++z_-,\qquad U_2=-J(z_+-z_-).
\]
Substitute \(z_n=(U_1+nJ U_2)/2\) and add and subtract. With Pauli matrices on the **column index** and \(\mathcal A\) on the **angular components**, this gives
\[
 H\partial_r\binom{U_1}{U_2}
  =\big[r_0\sigma_3+r_1\sigma_1+(U+\mathcal A)\sigma_2\big]\binom{U_1}{U_2}. \tag{R3}
\]
The tensorProduct check takes both columns and their angular derivatives as independent two-vectors. Thus (R3) precedes any spectral expansion. All intermediate maps are invertible when \(D V\ne0\).

Return to the opening notation with \(x=r_-/r_+\). For the signed Fourier numerator in R.4 write \(K_{\rm mode}\) to distinguish it from the radial factor \(K(r)\). Then
\[
 -K_{\rm mode}=s\delta [A\sigma+m\Omega(t-1/2)(r+R)],\quad
 az=s[(a^2+e)\delta\sigma-m\Omega P(R)],\quad H=\delta\sqrt{\widehat D}.
\]
In particular \(az=s Z\). Along paths multiply (R3) by \(\dot r/H=\dot t/\sqrt{\widehat D}\) to obtain the evolution in Lemma S.4. No frequency derivative of the angular change of variables occurs at the top polynomial degree.

## Lemma R.5. Future collars and both polar caps

The divided columns below are smooth with values in \(\mathscr H=L^2((0,\pi),d\theta/G_\theta;\mathbb C^2)\) up to each future horizon, with the extra zero indicated for the second entry.

Use \(i_h=1,c\) for the horizon radius, \(\zeta=1,-1\) respectively, and \(\xi=(A(i_h)\omega-a\Xi m)/D'(i_h)\). Substituting
\(dt_*=dt_{BL}+\beta A\,dr/D,\ d\phi_* = d\phi_{BL}+\beta a\Xi\,dr/D-\omega_0 dt_*\)
in the top coefficient gives the BL spatial factor
\[
 \exp\left(-i\int \beta(A\omega-a\Xi m)\,dr/D\right)
  =|r-i_h|^{-i\zeta\xi}\ \times\ \text{smooth unit on each side}.
\]
This sign is independent of \(s\). In the regular coordinates the time and angular parts of \(e_0\) acquire the factor \(1+\beta\) on \((A,a\Xi-\omega_0 A)/D\), those of \(e_1\) the factor \(1-\beta\) on \((A,a\Xi-\omega_0 A)/(2R_2)\). Thus \(D e_0,D^{-1}e_1\) are smooth nondegenerate legs at the event horizon, and \(e_0,e_1\) themselves at the cosmological horizon. The transverse leg has no radial component. For primed fields the boost is reversed. The boost weights of \((P_0,P_1,\kappa,\sigma_N)\) are \((2,1,2,1)\) in the corresponding ordering. Removing the Fourier power gives, with \(\tau=\zeta s\),
\[
 \begin{array}{c|cc}
     & (p,k_N)&(j,d)\\ \hline
 \tau=+1 &D^{-2}&D^{-1}\\
 \tau=-1 &1&1
 \end{array}
\]
where each entry means the weight times an arbitrary smooth amplitude. In particular the \(D^2,D,D^2,D\) in the second rescaling in R.4 are essential.

Write \(X_n^{-1}=E+nH B_1\) with the angular factor \(Z\) of R.4. Both matrices are smooth in \(D\) and the other regular factors by the common determinant. If \(A_1=(p,-2Qk_N)^t,A_2=(j,-2Qd)^t\), the two columns are, up to \(2\sqrt{P Z}D^{5/4}V^{1/2}\),
\[
 H B_1 A_1+i E A_2/H,\qquad -J(E A_1+i B_1 A_2).
\]
Consequently the powers of \(D\) after removing the Fourier factor are \((-1/4,-3/4)\) for \(\tau=1\) and \((3/4,5/4)\) for \(\tau=-1\). Let
\[
 Y=\widehat D^{-1/4}(U_1,i\sqrt{\widehat D}\,U_2)^t,\qquad
 \mu_{i_h}=1/2+is\xi .
\]
In the inward distance \(d_h\), this means
\[
 Y=d_h^{-\tau\mu_{i_h}}
   \begin{cases}
       (a_1,a_2)^t,&\tau=1,\\
       (a_1,d_h a_2)^t,&\tau=-1,
   \end{cases}
\]
with smooth angular Hilbert-space amplitudes. Strip out the indicated powers in the input and both output entries, including the extra zero. Up to nonzero constant and smooth scalar factors and left multiplication of the second row by \(-J\), the two by two block matrix on the smooth amplitudes is
\[
 \begin{pmatrix}
 D^{(1-\tau)/2} B_1 & i E\\
 E & i D^{(1+\tau)/2} B_1
 \end{pmatrix}.
\]
Indeed the \(H B_1\) term has one more power of \(D\) than the \(i E/H\) term before the input weights. At \(D=0\), \(E=X_n^{-1}|_{H=0}\) is invertible, so the resulting matrix is invertible by a block permutation. This uses the inverse transform convention of R.4 and factors out the common polar half-power. At synchrony \(\xi=0\) the extraction is unchanged. No trace has been set to one and no component has been divided by \(\xi\) or \(\mu_{i_h}\).

Here is the simultaneous cap check. In regular coordinates the transverse leg, up to \(1/(\sqrt2 f)\), has angular part \(G_\theta\partial_\theta+i(\Xi-\omega_0 a\sin^2\theta)\partial_{\phi_*}/V\) and time part \(ia\sin^2\theta\,\partial_{t_*}/V\). In either round polar disk of geodesic radius \(d\), the leading angular term is a smooth radial factor times
\(\pm\partial_d+i d^{-1}\partial_{\phi_*}\), with sign \(+\) at the north pole. The error is \(O(d)\partial_{\phi_*}\) with coefficient \(d\) times a smooth function of \(d^2\). The time coefficient has the same parity. Multiplication by \(e^{\pm i\phi_*}\) with the corresponding sign makes the leading term constant in Cartesian components up to its smooth factor and makes both errors smooth. The boosted real legs have smooth coefficients times the smooth rotation field. Thus the frame construction in R.1 works at the corners in ordinary disks. Spin phases removed on the punctured disk have modulus one and do not depend on radius \(r\). The remaining divided amplitudes before azimuthal extraction have all radial derivatives locally bounded, even as the pole is approached, times the explicit \(V^{1/2}\). Dominated differentiation gives smooth radial dependence in \(L^2(d\theta/G_\theta;\mathbb C^2)\), also after Fourier extraction. On interior radial intervals (R3) then gives \(\mathcal A U_i\in L^2\) distributionally by solving for it in the other row. This is the domain input to the projection argument.

The proof also applies in \(D<0\) on both sides separately with a constant choice of branch of powers of \(D\), using \(|r-i_h|\) in the phase. The original tetrad contains no \(H\), and all transformed identities are algebraic with \(H^2=D\). Taking a pointwise Hermitian adjoint of a matrix involving \(H\) there would erroneously conjugate the branch. Vanishing exterior fields give flat regular amplitudes at each horizon. The projected systems in \(Y\) have a simple pole there, so flatness gives zero in the collars by the power bound for their fundamental matrices. On each ordinary component inversion yields \(P_0=P_1=\kappa=\sigma_N=0\) **at order one** in both sectors, as soon as the spectral argument has killed the columns. Apply also to the conjugate sector and use continuity. In particular both Maxwell null lines are geodesic and shear-free to first order on the whole product.

For the algebraic verification, the routines `formal`, `stressRotation`, `chart`, `tensorProduct` in `modes/radiation.cpp` check polynomial identities over the rationals. A vanishing remainder after successive exact divisions proves ideal membership even without a Gröbner basis. The relations are applied only after clearing denominators that are nonzero on the chart. The real-parameter part checks \(q,b_g,k,\eta,P_r,Z_{\rm angular},kP_r Z_{\rm angular},\Sigma,q/\Sigma^2,Mr-q>0\) using \(4^3\) closed cells with the whole radial and polar ranges in each cell. Branch choices in the collars use algebraic continuation. The calculations apply on each coordinate chart and leave the smoothness and gluing conclusions to the preceding argument.

## Lemma S.1. Scaled equations and the angular domain

For the angular operator \(\mathcal A\) of R.4 the minimal and maximal domains agree, the resolvent is compact and the domain is independent of complex frequency. The physical solutions have exactly the regularity needed for projection on this domain.

To see the radial form explicitly, take \(u=(U_1,U_2)^t\) from (R3) and temporarily let \(u_1,u_2\) stand for the two angular columns. Write \(G=G_\theta\), \(J=i\sigma_2\). On the gap set \(\widehat D=t(1-t)K\) and
\[
  Y=\widehat D^{-1/4}(u_1,i\sqrt{\widehat D}\,u_2)^t .
\]
The required radial equation after extracting the top time coefficient is
\[
 \partial_tY=
 \begin{pmatrix}
  d & (T-\mathcal A-U-isB_2 Z)/\widehat D\\
  -T-\mathcal A-U+isB_2 Z&-d
 \end{pmatrix}Y ,
 \quad B_2=\frac{2Q(Mr-q)}{kP_r},
 \tag{S1}
\]
\[
 d=\frac{\widehat D_t}{2\widehat D}
 +\frac{is[A_r\sigma+m\Omega(t-1/2)(r+R)]}{\widehat D}
 -\frac{3r\delta}{P_r}+\frac{2isq\delta Z}{kP_r}.
\]
Indeed multiplying (R3) by \(\delta/H\) and the displayed diagonal change of variable gives this identity, with the rescaling differentiated as in S.4. Thus all longitudinal coefficients outside \(\mathcal A\) are scalar angular multipliers. This last assertion is essential for projection.

At \(i=1,c\) use \(\zeta=1,-1\), respectively, \(t_i=0,1\), inward distance \(w=\zeta(t-t_i)\), \(\Omega_i=a\Xi/A_i\),
\[
 d_i=\Omega(1/2-t_i)(i+R)/A_i,\qquad
 \xi_i=\zeta A_i(\sigma-md_i)/K_i,\qquad
 \mu_i=1/2+is\xi_i.
\]
Here and below evaluate the coefficients at the corresponding endpoint even on the scaled face. The future power in \(Y\) is \(-\zeta s\mu_i\). Both entries after division are smooth in \(w\) with values in \(\mathscr H=L^2((0,\pi),d\theta/G;\mathbb C^2)\). The second divided entry has an additional zero when \(\zeta s=-1\). These hypotheses permit zero traces.

Start with the model on the flat interval, writing \(u=sm,\ v=\cos\theta,\ l=\sin\theta,\ L=(u+3v/2)/l\),
\[
 D_b=-J\partial_\theta-L\sigma_1+b\sigma_3,\qquad b\in\mathbb R.
\]
The two formal scalar expressions in \((D_b^2-b^2)\) are
\[
 -\partial_\theta^2+\frac{(u+kv)^2-1/4}{l^2}+c_k,\qquad
 (k,c_k)=(1,-5/4),(2,7/4).
\]
Indeed the respective products are \((-\partial-L)(\partial-L)\) and \((\partial-L)(-\partial-L)\). For \(A=|u+k|,\ B=|u-k|\), factor out
\(f=(1-v)^{A/2+1/4}(1+v)^{B/2+1/4}\).
Direct differentiation on \(f p(v)\) gives the polynomial operator
\[
 -(1-v^2)p''+[A-B+(A+B+2)v]p'
 +[((A+B+1)/2)^2-k^2+c_k]p.
\]
It is symmetric for the weight \((1-v)^A(1+v)^B\) by integration by parts. The monic orthogonal polynomials are eigenvectors by degree triangularity. Polynomials are dense by uniform approximation followed by density of continuous functions, and multiplication by \(f\) implements the change of measure. Thus the scalar bases have eigenvalues \((\ell-1)(\ell+2)\), \(\ell=\deg p+\max(k,|u|)\).

The first basis maps under \(\partial-L\) to the second at the same \(\ell\), with norm multiplier \(\sqrt{(\ell-1)(\ell+2)}\). To check the endpoints, at the north pole the first basis behaves like \(\theta^{|u+1|+1/2}\) times an even analytic factor. When \(u\ge-1\) the leading term cancels under \(\partial-L\), giving the power \(|u+2|+1/2\) or higher. When \(u\le-2\) loss of one power is allowed. At the south pole use \(-u\) instead. The squared equation intertwines on the open interval. Pairing against the second basis has vanishing Wronskian endpoints, including coincident half-powers by cancellation of the leading terms. This proves the claimed mapping, with its norm from one integration by parts. Every second basis vector is paired. The first leaves just the possible level \(\ell=1\) with eigenvalue \(b\). All paired levels have signs \(\pm\sqrt{(\ell-1)(\ell+2)+b^2}\).

Each resulting first-order eigenvector is in the graph closure of smooth compactly supported columns. At an endpoint of distance \(z\) use a smooth cutoff between \(\epsilon^2,\epsilon\) with derivative bounded by \(C/(z|\log\epsilon|)\). The squared commutator cost for an \(O(z^{1/2})\) vector is \(O(1/|\log\epsilon|)\). The closed symmetric minimal realization thus contains the self-adjoint direct sum diagonal in the complete eigenbasis. It equals this direct sum and hence its adjoint, the maximal distributional \(L^2\) realization. This proof includes the critical residue \(1/2\). No second-order endpoint condition has been imposed.

Flatten \(d\theta/G\) by \(z=\beta\int_0^\theta G^{-1}d\theta,\ \beta=\pi/\int_0^\pi G^{-1}d\theta\), including the constant unitary normalization. Then
\[
  \mathcal A=A_0+B_\omega,\qquad A_0=\beta D_0\quad\text{in }z.
\]
For example the north coefficient of \(\sigma_1\) is \(-\sqrt\Xi(sm+3/2)/\theta+O(1)\), hence \(-\beta(sm+3/2)/z+O(1)\). At the south it is \(\beta(3/2-sm)/(\pi-z)+O(1)\). All other remainders are bounded, for fixed labels. Therefore \(B_\omega\) is bounded multiplication, Hermitian for real frequency, affine in \(\omega\). Minimal and maximal domains remain equal to \(\operatorname{Dom} A_0\) by graph norm equivalence. There are exactly the square-integrability requirements on the column and the image. In particular finite contour projections have range in this domain. The model spectrum gives compact resolvent and uniformly bounded counts in intervals of fixed length, for these fixed \(s,m\). A Neumann series for \(1+B_\omega(A_0-z)^{-1}\) when \(|\Im z|>\|B_\omega\|\) gives compact resolvent for \(\mathcal A\) as well. In particular its resolvent has only isolated finite-rank principal parts. Indeed at one resolvent point \(z_*\) factor out the fixed resolvent and invert \(I-(z-z_*)(\mathcal A-z_*)^{-1}\). On any finite disk replace the compact coefficient by a finite-rank approximation with norm error less than half the reciprocal of the disk radius about \(z_*\), invert the error by a Neumann series, then invert a finite matrix with determinant one at \(z_*\). The resolvent identity on two nested circles gives idempotence of each Riesz projection and commutation on the domain. The restriction to its range has spectrum inside the circle, by the contour formula for its inverse off the disk. Physical graph regularity is proved in S.2.

## Lemma S.2. Detection and restriction to a single separated equation

If all single-eigenvalue contour projections of a vector vanish, the vector is zero. Consequently a nonzero radiative column in the gap would yield a scalar angular eigenvalue and a nontrivial radial match with the prescribed future powers. Once those matches are excluded, no nonzero radiative column on the extensions is possible.

For clarity, let \(a_0=\|B_\omega\|\), \(H_0=2+2a_0\). Suppose every finite single-eigenvalue contour projection kills \(v\in\mathscr H\). Then \(f(z)=(\mathcal A-z)^{-1}v\) is entire. The pole part at an eigenvalue acts only through that projection, by the finite-dimensional nilpotent inverse on its range. Above and below the strip \(|\Im z|\le H_0\),
\(\|f(z)\|\le\|v\|/(|\Im z|-a_0)\).

Translate by any sequence \(R_n\to+\infty\), split off the orthogonal spectral window \([R_n-6H_0,R_n+6H_0]\) of \(A_0\), and subtract \(R_n+z\) from \(\mathcal A\). For \(|z|<3H_0\) the complementary block has inverse bounded by \((3H_0-a_0)^{-1}\). The off-diagonal blocks are bounded by \(a_0\). The Schur complements on the window are holomorphic, of bounded size and uniformly bounded norm there. Pass to constant dimension, identify the windows unitarily with that fixed finite space, and extract a locally uniformly convergent subsequence by Cauchy estimates. At \(2iH_0\) their inverses are compressions of the bounded full inverses. Thus the limiting determinant is nonzero there, also for the empty window with determinant one. Choose a vertical segment \(\Re z\in(-1,1)\) fixed, \(-H_0\le\Im z\le H_0\), avoiding its isolated zeros. Block inversion gives a uniform bound along the translated escaping segments of this subsequence. Repeat at negative infinity. Rectangles between these segments bound every scalar pairing of \(f\) by the maximum principle. Liouville and decay at imaginary infinity give \(f=0\), hence \(v=0\). This proves detection without a bound on the norms of the individual projections or a basis expansion for the nonnormal operator.

On an open radial interval away from the horizons, the angular columns have all radial derivatives in \(\mathscr H\). Their angular images belong to \(\mathscr H\) by solving the two off-diagonal rows of (S1) for \(\mathcal A Y_j\). Differentiating those rows proves the same statement for every radial jet. On the punctured interval these identities are distributional. Their right sides lie in \(\mathscr H\) by R.5, which suffices by S.1. At the future faces \(\mathscr H\)-valued smoothness of the divided entries suffices. In fact write \(Y=w^\rho(a_1,a_2)^t\), \(\rho=-\zeta s\mu_i\), and \(\zeta d=\mu_i/w+d_{\rm reg}\). The first row solves for \(\mathcal A a_2\) with all \(1/w\) terms multiplied by \(\widehat D\). The second gives
\[
 \mathcal A a_1=(-T-U+isB_2Z)a_1
 -\zeta\big(\partial_w a_2+d_{\rm reg}a_2+(\rho+\mu_i)a_2/w\big).
\]
The singular numerator vanishes on the minus branch by its scalar factor and on the plus branch by the extra trace zero. Thus the images extend smoothly in \(\mathscr H\). Closedness of \(\mathcal A\) applied to traces and difference quotients gives smoothness in the graph norm as well. A contour projection is a fixed bounded map there, commutes with the radial derivatives and scalar weights, preserves all stated zero traces, and commutes with \(\mathcal A\) on the open-interval domain. All angular statements hold at a simultaneous cap and horizon by the uniform radial derivative bounds in R.5.

A nonzero angular column at one radius therefore has a nonzero finite projection. Triangularize \(\mathcal A\) on that range in an upper triangular basis, and choose the **last** coordinate nonzero in either projected column somewhere on the connected interval. All later coordinates vanish identically, so both entries of this coordinate satisfy (S1) with \(\mathcal A\) replaced by a single eigenvalue \(\lambda\). This works also for a Jordan block. Taking just the first coordinate in an upper triangular basis can retain a forcing from the next coordinate.

Take an azimuthal Fourier coefficient of the regular radiative fields and their highest nonzero polynomial time coefficient. For a fixed frequency, all lower-degree terms from time differentiation drop out at this degree. A change to BL time translates a polynomial by a radial function and multiplies its leading coefficient only by the common exponential phase. The regular frame changes and the Fourier restriction preserve nonvanishing somewhere off the axes when that coefficient is nonzero. This argument takes the degree of the **radiation**, which can be lower than that of the metric. In a conjugate system use \((-\bar\omega,-m)\), with the same imaginary part.

The gap exclusion below kills this coefficient throughout the gap. It cannot be supported solely in a collar. Smoothness then gives flatness in every regular radial jet at the adjacent horizon, uniformly on the compact caps. The BL phase, boosts and algebraic transformations used in (S1) on the far side cost at most powers of the distance for each fixed jet. Consequently \(Y\) remains flat in \(\mathscr H\). For a nonzero projected last coordinate the ordinary equation there has matrix \(O(1/|w|)\), and a fundamental solution from distance \(\epsilon\) to any small fixed positive distance on that side grows at most \(C\epsilon^{-C}\) by integration. This contradicts flatness. Ordinary uniqueness extends the conclusion throughout both collars. No analytic continuation of the physical fields through a characteristic face is assumed. The argument applies separately to each azimuth and sign, and descends in polynomial degree. Fourier uniqueness on the open caps and smoothness across the fixed sets finish this reduction.

## Lemma S.3. Angular comparison, including the unpaired level

Let \(j=|m|\). Let \(\Omega'\) lie between \(a\Xi/(c^2+a^2)\) and \(a\Xi/(1+a^2)\), endpoints included. Write \(\nu=M/Q\) with \(Q>0\), \(\alpha=ha^2\). Every eigenvalue of the **coupled** angular pencil at complex \(\omega\) satisfies
\[
 |\lambda-\lambda^0|
 \le E_0+E_1 j + c_\omega |\omega-m\Omega'|+\tfrac12\alpha |\lambda|,
 \qquad
 \lambda^0=\pm\sqrt{9\nu^2/4+(\ell-1)(\ell+2)}
 \tag{A1}
\]
for some comparison index \(\ell\ge\max(1,j)\). At \(\ell=1\) only the **negative** sign occurs. This comparison need not define a label continued in frequency.
On \(x\in[.21,.22],\ c\in[1,1.03],\ a\in[.20,.21]\) the constants satisfy
\[
 E_0<.081,\quad E_1<.17,\quad \alpha/2<.0065,\quad c_\omega<.67,
 \qquad 1.344<\nu<2,\quad \nu^2>1.807 .
\]
In addition
\[
 |\Re\lambda|\ \ge\ 3\nu/2-E_1j-c_\omega|\omega-m\Omega'|. \tag{A2}
\]
In the following calculation \(U,R,H\) are local names for angular quantities.

Set \(v=\cos\theta,\ l=\sin\theta,\ G=\sqrt{1+\alpha v^2},\ V=lG,\ B=V^2,\ \eta=e/a^2\). Use the auxiliary quantities
\[
 L=k/q=1/\eta+\alpha\eta,\quad H_v=1/\eta-\alpha v^2,\quad
 H=H_1,\quad d_v=v^2+\eta,\quad D_v=B+\nu^2v^2=d_v H_v .
\]
These identities follow by \(1/\eta-\alpha\eta=\nu^2-1+\alpha\). In particular \(H=\nu^2-1+\alpha\eta>0\).

With \(J=i\sigma_2\), choose the angle \(\chi\) increasing from 0 to \(\pi\) with \((\cos\chi,\sin\chi)=(\nu v,V)/\sqrt{D_v}\). The multiplication \(U=\exp(-\chi J)\) is unitary for \(d\theta/G\). In the equation for \(U^*u\) a coefficient pair of \((\sigma_1,\sigma_3)\) transforms by
\[
 \begin{pmatrix} C&S\\-S&C\end{pmatrix},
 \quad C=1-2B/D_v,\qquad S=-2\nu v V/D_v.
\]
This matrix sends \((V,\nu v)\) to \((-V,\nu v)\) and \((C,S)\) to \((1,0)\). The derivative contributes the scalar \(-G\chi'=-\nu(1+\alpha v^4)/D_v\). Including the old scalar gives \(-\alpha\nu v^2/H_v\).

For verification of the other terms, first factor \(3/2\) from the pair independent of \(m,\omega\). Before rotation it is
\[
 \binom{B'_v/(2V)-2Vv/d_v}{-\nu+2\nu\eta/d_v}
 =
 \begin{pmatrix}C&-S\\S&C\end{pmatrix}
 \binom{B'_v/(2V)}{-\nu} - \frac{2\alpha v}{H_v}\binom{V}{\nu v}.
\]
At \(\omega=m\Omega'\), factor \(sm\) from the other pair and put
\[
 p=\Xi-a l^2\Omega',\qquad
 \zeta=\Xi-a(1+\eta)\Omega',\qquad
 R=\frac{\alpha\Xi+a\Omega'H}{L}.
\]
Then its unrotated expression is
\[
 -\frac pV\binom10 + \frac{2\zeta}{L d_v}\binom{V}{\nu v}
 =-\frac pV\binom{C}{S}-\frac{2R}{H_v}\binom{V}{\nu v}.
\]
Here \(p-\zeta=a d_v\Omega'\), \(L-H_v=\alpha d_v\). Consequently the \(\sigma_3\) coefficient **before division by** \(G\) is
\[
 -3\nu/2-3\alpha\nu v^2/H_v-2smR\nu v/H_v .
\]
Taking the real part of the expectation after left multiplication by \(\sigma_3\) removes the derivative and \(\sigma_1\) terms by anticommutation. The scalar term can cancel at most \(\alpha\nu v^2/H_v\). This gives \(|\lambda|\ge3\nu/2-2jR\nu/H\) at the real frequency. The identity on compactly supported smooth spinors extends in the graph norm by the compact-core proof in S.1.
For a complex frequency applied to a unit eigenvector, the additional perturbation has norm at most \(c_\omega|\omega-m\Omega'|\) by the next computation. The left side is \((\Re\lambda)\langle\sigma_3 v_*,v_*\rangle\) with \(v_*\) the rotated unit column, and the absolute value of the expectation is at most one. This proves (A2), including the case when the right side is negative.

After dividing by \(G\) and using \(d\theta\), the reference operator is
\[
 D_{-3\nu/2}=-J\partial_\theta-\frac{sm+3v/2}{l}\sigma_1-\frac32\nu\sigma_3 .
\]
By S.1 its first-order spectrum is precisely the signed ladder in (A1), with a single negative sign at \(\ell=1\). At the reference frequency the rotated operator, divided by \(G\), differs from it by bounded multiplication.

The scalar difference is \(-\alpha\nu v^2/(H_vG)\) and the two Pauli differences are
\[
 \binom{\alpha v l(3/(2G^2)+3/H_v)}
 {3\nu(1-1/G)/2-3\alpha\nu v^2/(H_vG)}
 + sm\binom{l[(a\Omega'-\alpha)/G^2+2R/H_v]}{-2R\nu v/(H_vG)}.
\]
Use \(0\le1-1/G\le\alpha v^2/2\), take the larger absolute contribution in the subtraction in the lower entry, and use \(l^2+v^2=1\). Valid operator norm bounds for the constant error and the error per unit \(j\) are
\[
 E_0=\alpha[\nu/H+\max\{3/2+3/H,3\nu/H,3\nu/4\}],\quad
 E_1=\max\{a\Omega'-\alpha+2R/H,2\nu R/H\}.
\]
Here \(a\Omega'\ge\alpha\) since \(hc^2<1\). Before division, the frequency derivative has two Pauli entries
\[
 sa\left((l^2/V,0)-\frac{2(1+\eta)}{L d_v}(V,\nu v)\right).
\]
Its norm squared is
\(a^2[l^2/G^2+4(1+\eta)H/L^2]\) by \(D_v=d_v H_v\) and
\((1+\eta)H_v-l^2L=d_v H\). Take
\(c_\omega^2=a^2[1+4(1+\eta)H/L^2]\), also valid after unitary rotation and division by \(G\ge1\). The right side in the divided equation is \(\lambda/G\) times the vector. This vector lies in the maximal domain of \(D_{-3\nu/2}\) since the coefficient differences are bounded and \(G,G^{-1}\) are bounded. For a unit vector in the divided space the norm of \((D_{-3\nu/2}-\lambda)v_*\) is at least the distance to the spectrum by the orthonormal expansion. This proves (A1).

**Rational evaluation.** `modes/angular_bounds.py` uses only rational arithmetic and integer square roots. Put \(A=a^2,\ y=A-.04\). It first certifies
\[
 1.807+18y+130y^2+2(.22-x)<\nu^2<4,\qquad Q^2>0 .
\]
Indeed with \(D=1/h,\ Y=xc(1+x+c)-AD,\ N=(1+x)(x+c)(1+c)\), one has \(\nu^2=N^2/(4DY)\). Clearing denominators leaves three polynomials of coordinate degrees at most \((5,4,5)\) in \((x,c,A)\). Tensor Lagrange interpolation followed by a change to the Bernstein basis verifies positivity of every coefficient on four prisms spanning the full box.

For the remaining bounds in each rational cell let \(u\) be the lower bound for \(\nu^2-1\) from that polynomial, \(n\) a rational upper rounding of \(\sqrt{1+u}\), \(z\le\alpha\le b\), \(A\le B_*\). Set \(p_*=z/(u+z+z/u)\). Then
\[
 H\ge H_*=u+p_*,\qquad L\ge L_*=u+z+2p_*,\qquad
 L^2/H\ge 2L-H\ge u+2z+3p_*.
\]
To see this first evaluate the right sides at \(u=\nu^2-1,z=\alpha\) using \(\eta=1/(u+z+z\eta)\le1/u\). The three expressions increase with both arguments. On \(u>.8,\ 0<z<.017\) their \(u\)-derivatives exceed \(.92\), and their values are below \(u+.10\). Thus their ratios to \(\sqrt{1+u}\) also increase in \(u\). This justifies \(\nu/H\le n/H_*\), \(\nu/L\le n/L_*\) without treating \(n\) as an upper bound on \(\nu\).

For \(E_1\), use \(a\Omega'-\alpha\le(B_*-z)/(1+B_*)\) and
\[
 R/H\le r_*=(1+b)\left(\frac{B_*}{1+B_*}+\frac b{H_*}\right)/L_*,
 \qquad \nu R/H\le n r_* .
\]
For \(E_0\) also use \(3\nu/4<3/2\), and for \(c_\omega\) use \(\eta=1/(H+\alpha)\). The final checks cover all cells including faces. The numerical certificate concerns inequalities for the angular operator. It leaves the radial matching problem separate.
In detail the Bernstein test uses the larger box \([.16,.22]\times[1,2.1]\times[.04,.0576]\) in \(x,c,A\), cutting \(c\) at \(1.1,1.3,1.6\). The change of basis is exact since \(x^k=\sum_{i=k}^n\binom{i}{k}\binom{n}{k}^{-1}B_{i,n}(x)\) for the Bernstein polynomials \(B_{i,n}\) on the unit interval. The nodal transform is a tensor product and the basis functions are nonnegative and sum to one. The subsequent narrow-box bound uses \(3\times2\times100\) rational cells on \([.21,.22]\times[1,1.03]\times[.04,.0441]\). The monotonicities used there follow directly from \(p_{*,z}=u/(u+z+z/u)^2>0\), \(p_{*,u}\ge-z/u^2\), and \(0<p_*<z/u\). Endpoints in \(\alpha\) use that \(A/(1+x+x^2+c(1+x+c)+A)\) increases with \(A\) and decreases with the two other variables.

## Lemma S.4. One complex bound along a fixed real affine pencil

Assume a joint zero at the initial geometry \(\delta_i>0\). Use \(\sigma_i,\lambda_i\) for its values. Set \(\Omega'=\Omega\) in S.3. A unit eigenvector \(v_i\) in \(d\theta/G\) gives
\[
 \lambda_i=\lambda_*+b_i\sigma_i,\quad
 \lambda_*=\langle v_i,\mathcal A(m\Omega)v_i\rangle,\quad
 b_i=\delta_i\langle v_i,\partial_\omega\mathcal A\,v_i\rangle .
\]
Here the inner product is conjugate linear in the first entry. Both coefficients are real and \(|b_i|\le .67\delta_i\). Hold \(x,a,m,s,\lambda_*\) fixed. For a deformation parameter \(u\in[0,1]\) let
\[
 (b,\delta)=
 \begin{cases}
 ((1-2u)b_i,\delta_i)& 0\le u\le1/2,\\
 (0,(2-2u)\delta_i)&1/2\le u\le1 .
 \end{cases}
\]
Use \(\lambda=\lambda_*+b\sigma\) in the radial ODE, recomputing \(h,M,Q,\Omega\) and the other geometric coefficients for the current \(\delta\). Set \(p=.0201\), so \(|b|\le p\). The angular equation is used only at the initial zero.

Every match on this path with \(y=\Im\sigma\ge0,\ X=|\Re\sigma|,\ L=|\Re\lambda|\) satisfies
\[
  X+y<1.25+.45L+.35j. \tag{S2}
\]
A match means a nonzero solution with the smooth divided germs specified at both ends, including the extra zero at the plus exponent. This definition applies even before choosing a holomorphic normalization.

**Proof.** On a complex path write \(p_t^2=t(1-t)\), \(W=\dot t/(p_t\sqrt K)\), \(B=\dot t/p_t^2\), continuing the roots from their positive interior values. The undivided radial evolution from (R3) is
\(\dot u=(R_p+iS_p)\cdot\sigma_{\rm Pauli}\,u\), using real three-vectors \(R_p,S_p\) with complex sum \(A^p\). Directly using \(K_{\rm mode}\) in R.4 gives
\[
\begin{aligned}
 A_3^p &= C_0+is(F\sigma+fm),& A_1^p&=iTW+s(G_1\sigma+g_1m),&
 A_2^p&=(\lambda+U)W,\\
 C_0&=3B(1-2t)/4+\delta\dot t(3K'_r/(4K)-3r/P_r),\\
 F&=BA_r/K+2q(a^2+e)\delta^2\dot t/(kP_r),&
 G_1&=2Q(Mr-q)(a^2+e)\delta W/(kP_r),\\
 f&=\Omega[B(t-1/2)(r+R)/K-2qP_R\delta\dot t/(kP_r)],&
 g_1&=-2Q(Mr-q)\Omega P_R W/(kP_r).
\end{aligned}
\]
Changing to \(Y\) subtracts \(\dot{\widehat D}/(4\widehat D)\) from \(A_3^p\), multiplies the upper entry \(A_1^p-iA_2^p\) by \(-i/\sqrt{\widehat D}\) and the lower by the reciprocal, giving (S1). These computations also give (S1) and the path equation at \(\delta=0\) by coefficient limits. The Pauli identity
\((a\cdot\sigma)(b\cdot\sigma)=(a\cdot b)I+i(a\times b)\cdot\sigma\)
shows that for \(v=e^{-w_0\tau}u\), \(n\in\mathbb R^3,\ w_0\in\mathbb R\), the half derivative of \(v^\dagger(n\cdot\sigma_{\rm Pauli})v\) has matrix
\[
  (n\cdot R_p)I+(S_p\times n-w_0 n)\cdot\sigma_{\rm Pauli}.
  \tag{S3}
\]
Take \(t=(1+\exp(-\beta\tau))^{-1}\), \(\beta=1+.9i\) for nonnegative \(\Re\sigma\) and its conjugate otherwise. Put \(n=-s e_3,\ w_0=0\). For the first slope set \(V_x=\Im F-|\Im G_1|\), \(V_y=\Re F-|\Re G_1|-p|\Re W|\). The finite path check in `modes/paths.cpp` gives
\[
 V_y>V_x>0,\quad .45V_x>|\Im W|,\quad
 .35V_x>|\Im f|+|\Im g_1|,\quad
 1.25V_x>|\Re C_0|+|\Re(TW)|+|\Im(UW)|.
\]
Indeed \(B=\beta,\ W=\beta p_t/\sqrt K\). Write \(z=\exp(-\beta|\tau|/2)\), \(p_t=z/(1+z^2)\), \(t=1/(1+z^2)\) or its complement. The adaptive cover specified at the end of the chapter covers the entire geometry box in \(x,\delta,a\). It uses 640 equal intervals on \(0\le|\tau|\le12\) and one square of half-width \(1/400\) in \(z\) for the remaining tail, for both signs of \(\tau\). This square suffices since \(e^6>400\) by the first fourteen terms of its series.

To see the implication, \(n\cdot R_p=-s\Re C_0+X\Im F+y\Re F+m\Im f\) for the first slope. The norm of the traceless part is at most
\[
 |\Re(TW)|+X|\Im G_1|+y|\Re G_1|+j|\Im g_1|
   +L|\Im W|+p y|\Re W|+|\Im(UW)|
\]
by \(|\Im\lambda|\le p y\). Conjugating the geometry gives the other slope with the sign of \(\Re\sigma\) reversed. Thus failure of (S2) makes (S3) strictly positive.

The bend from the real segment to the spiral crosses no additional singularity. For \(|\tau|\le1.7\) the cosine of the phase is nonnegative, so \(0\le\Re t\le1\). Beyond it the distance to the closer endpoint is at most \(1/(e^{1.7}-1)<.23\). Thus \(\Re r>.99\). The real roots of \(K\) and \(P_r\) are outside the region, as \(e<.1\) by the geometry check of `modes/paths.cpp`. The branch \(\sqrt K\) agrees with the principal one because the imaginary part of \((r-x)(r+d_0)\) has the sign of \(\Im r\) on this half-plane and the real-axis value is positive. The divided germs converge by the first part of S.6 independently of (S2). To justify both ends simultaneously first truncate the path in their common convergence neighborhoods, deform the intervening compact arc and carry the logarithms of the two ends continuously in the deformation. Uniqueness and continuation on each compact arc leave the matched solution on both prescribed germs.

On either tail the inward distance \(w\) satisfies \(\log w=-\beta|\tau|+O(1)\) on that lift. In the undivided components the smallest real part of the geometric power is \(-3/4\). The common frequency power contributes
\((A_i/K_i)[y+\Im\beta\,(\Re\sigma-md_i)]\)
to the exponential decay rate. Since \(|d_i|<.21,\ K_i<A_i\) at both ends by the same geometry test, the rate is bounded below under failure of (S2) by
\[
 -3/4+(A_i/K_i)[y+.9(X-.21j)]>0.
\]
Indeed \(y+.9X-.189j\ge.9(1.25+.45L+.35j)-.189j\).
The current cannot be strictly increasing with two zero limits. This proves (S2).

## Lemma S.5. Propagation of the angular bounds


Write the initial and later bounds from (S2) in affine form. Put \(s_j=p(1.25+.35j),\ t_0=.45p,\ S_j(L)=s_j+t_0L,\ d_j=.081+.17j,\ \epsilon=.0065,\ \tau=\operatorname{sgn}\lambda^0\). By (A1) and \(|\Im\lambda_i|\le p y_i\) the initial inequality gives
\[
 |\lambda^0|\le\tau\Re\lambda_i+d_j+\epsilon L_i+(1+\epsilon)S_j(L_i).
\]
Use \(E_j=2.016,2.84\) on the low negative and positive branches at \(j=0,1\), \(2.84+.90(j-2)\) for \(2\le j\le6\), and \(j+.5\) for \(j\ge6\). Both bounds may be used at \(j=6\). These are lower bounds by squaring and \(\nu^2>1.807\). Indeed \(|\lambda_i|\le L_i+p y_i\) and \(.67\delta_i|\sigma_i|\le p(X_i+y_i)\). To check the sign, if \(\tau\Re\lambda_i\le0\), the displayed right side is at most \(d_j+(1+\epsilon)s_j\), since \(-1+\epsilon+(1+\epsilon)t_0<0\). This contradicts \(E_j>d_j+(1+\epsilon)s_j\) on every row. The same inequalities with the established sign give
\[
 I_j=\frac{(E_j-d_j)/(1+\epsilon)-s_j}{1+t_0}\le L_i,\quad
 F_j=(1-t_0)I_j-s_j\le\tau\lambda_* .
\]
Use \(I_j=(2.016-.17j-s_j)/(1+t_0)\) instead on the two low negative rows by the stronger initial inequality. At any subsequent match \(\tau\Re\lambda\ge F_j-S_j(L)\), so the sign persists since \(F_j-s_j>0\) and \(t_0<1\). This gives \(L\ge(F_j-s_j)/(1+t_0)\). The rational endpoint and slope comparisons in `modes/pencil.py` give
\[
 -.625\le(\Re\lambda)^{-1}\le .45,\quad j/L\le1.35,\quad
 \delta X/L\le .045. \tag{S4}
\]

For these checks the targets after clearing denominators are affine in \(j\) separately on the intervals \([0,1],[2,6],[6,\infty)\), so endpoints and the final slope suffice. In particular the detuning estimate follows from \(1.05L>1.25+.35j\), (S2) and \(\delta\le.03\).

Independently of subsequent matching, if \(X\le.21j\) then \(\tau\Re\lambda\ge F_j-.21p j\). Hence for **every** such frequency, including the collision at positive imaginary part, and for the intercept itself, the following lower bounds hold.
\[
\begin{array}{c|cc}
 j&\tau=-1&\tau=1\\\hline
 0&1.93&2.63\\
 1&1.74&2.45\\
 j\ge2&2.27+.65(j-2)&2.27+.65(j-2)
\end{array} \tag{S5}
\]
Only the ellipse calculation needs the further gain from the angular mass polynomial. Let \(z=a^2-.04\) and
\(g_*=\sqrt{1.807+18z+130z^2+2(.22-x)}-1.344\in(0,.04)\).
The initial \(\nu>1.344+g_*\) by the angular Bernstein bounds. Add \(1.5g_*\) in the numerator of the stronger \(I_1\) for the negative branch. At \(j\ge2\) also use \(E'_j=2.839+.86(j-2)+g_*\) by squaring. Substitution in \(F_j-.21pj\) gives gains \(g_*\) at \(1,-\) and \(.90g_*\) at \(j\ge2\). In detail, for \(N=j-2\ge0,\ g=g_*\), subtracting \((E'_j)^2\) from \(j(j+1)-2+2.25(1.344+g)^2\) gives
\[
  .004335+(.11692-1.72g)N+.2604N^2+.370g+1.25g^2>0 .
\]
On substituting \(E'_j\), the affine excess of \(F_j-.21pj\) over \(2.27+.65N+.90g\) has intercept greater than \(.00318\) and coefficients of \(N,g\) greater than \(.00508,.07572\), respectively. The negative \(j=1\) multiplier is \(1.5(1-t_0)/(1+t_0)>1\). These are rational comparisons, also checked in modes/identities.py. The gain depends only on the **fixed** \(x,a\).

## Lemma S.6. All indicial rows and the exact future line

For the pencil in S.4 a nonzero future germ can be chosen holomorphically on the upper half-plane and across each real point, continuously along the whole parameter segment. The admissible subspace has dimension one even at synchrony and at a repeated root.

Return to \(i=1,c\) and its inward coordinate \(w\). In (S1) replace \(\mathcal A\) by \(\lambda\), and set
\[
  B(r)=T-U-\lambda-\mathrm i s B_2 Z,\qquad C(r)=-T-U-\lambda+\mathrm i s B_2 Z.
\]
Write the equation \(wY_w=(R_0+wR_1+\cdots)Y\). Then
\[
  R_0=\begin{pmatrix}\mu_i&b_0\\0&-\mu_i\end{pmatrix},
  \qquad b_0=\zeta B(i)/K_i .
\]
This \(b_0\) is a residue entry, unrelated to the geometry constant at the start of this chapter. For exponent \(\rho\) and divided coefficients \(a_n\) the recurrence is
\[
  ((n+\rho)I-R_0)a_n=\sum_{l=1}^n R_l a_{n-l}.\tag{S6}
\]
Every smooth divided solution has these Taylor equations even when some initial coefficients vanish. For large \(n\), on each compact parameter neighborhood, the inverse in (S6) has norm at most \(C/n\) by expanding about \(nI\). Take a common coefficient disk with \(\|R_l\|\le M r_0^{-l}\). At any smaller radius \(r_1\), the later \(r_1^n\|a_n\|\) are bounded by the previous maximum times \(CMr_1/(n(r_0-r_1))\). Thus the series converges locally normally once the finitely many starting coefficients are bounded, also for resonant smooth data at fixed parameters. The difference from a smooth divided solution is flat and solves a system with \(O(1/w)\) matrix. The same polynomial growth estimate as in S.2 kills it. This proves convergence **before** any spectral bound is used.

On the future plus branch \(\zeta s=-1\), use \(a_0=(1,0)^t\). The divisors are \(n,n+2\mu_i\), and \(\Re(2\mu_i)=1+2A_i y/K_i\). All positive rows invert, including exact synchrony, and the extra zero holds. On the future minus branch \(\zeta s=1\), use the preliminary \(v_0=(b_0,-2\mu_i)^t\). Here \(\Re(2\mu_i)=1-2A_i y/K_i\), and the divisors are \(n-2\mu_i,n\). There are two separate risks.

**Collision at \(\mu_i=0\).** This requires \(\Re\sigma=md_i,\ y=K_i/(2A_i)\). The real part of \(B(i)\) differs from \(T_i-U_i-\Re\lambda\) by \(sB_{2,i}\Im Z\), whose absolute value is
\[
 \left|\frac{Q(Mi-q)(a^2+e)\delta K_i}{kP_i A_i}\right|.
\]
Using (S5), the row certificate `modes/rows.cpp` gives \(|\Re B(i)|>1/2\), without assuming matching at the collision. Thus \(v_0\) is nonzero and the residue has a single eigenline there. In particular any smooth divided germ with zero initial coefficient is zero, since all positive rows invert. A logarithmic solution cannot be a smooth divided germ. No choice of a second residue eigenvector or division by \(\mu_i\) is needed.

**Resonance at \(1-2\mu_i=0\).** This requires \(\sigma=md_i\), including \(m=0\). The only possible failure of invertibility for \(n\ge1\) is at row one, since \(\Re(2\mu_i)\le1\) on this branch. With \(v_0=(b_0,-1)^t\), the compatibility test is
\[
 {\cal O}=(1,b_0)R_1v_0=0,
 \qquad I-(R_0+\tfrac12 I)=
 \begin{pmatrix}0&-b_0\\0&1\end{pmatrix}.
\]
In fact **compatibility fails uniformly** for \(v_0\). In the following formula \(i\) in a radial argument or as a real factor is the horizon radius and \(\mathrm i\) is the imaginary unit. All right-hand side quantities are evaluated at \(r=i\). Derivatives are in \(r\) with frequency held fixed. One has
\[
 \frac{\zeta K^2{\cal O}}{B} =
 BC-2K+2\zeta\delta K'+4\mathrm i s m\Omega_i i
 +2\zeta\delta K\left(-\frac{3i}{P}+\frac{2\mathrm i s q Z}{kP}\right)
 -\zeta\delta K\,\frac{B'}{B}. \tag{S7}
\]
Indeed \(\widehat D=w(1-w)K(r)\), \(r=i+\zeta\delta w\), and \(A_r\sigma+m\Omega(t-1/2)(r+R)=\zeta m\Omega_i w(r+i)\). The first diagonal entry of \(R_1\) is
\[
 -\tfrac12+\frac{\zeta\delta K'}{2K}
 +\frac{2\mathrm i s m\Omega_i i}{K}
 +\zeta\delta\left(-\frac{3i}{P}+\frac{2\mathrm i s q Z}{kP}\right).
\]
Its off-diagonal entries are \(b_0(1-\zeta\delta K'/K)+\delta B'/K\) and \(\zeta C\). Multiplying by the left and right vectors gives (S7).

Here \(P=P_i\) and \(U\) is the original radial coefficient. For the sign test define \(g=\Omega_i P_i B_2(i)\), \(g'=\Omega_i P_i B_2'(i)\), so \(g'=2QM\Omega_i/k-2i g/P_i\). The \(P_i\) in this derivative is **frozen**. In fact \(Z=-m\Omega_i P_i\) at synchrony, \(B=T-U-\lambda+\mathrm i s m g,\ B'=2U'+\mathrm i s m g'\), and \(\Re BC=(\lambda+U)^2-T^2+j^2g^2\). For the sign \(\tau\) of \(\lambda\) let \(L_0\) be the respective entry of (S5) at \(j_0=\min(j,2)\). Put \(D_0=L_0-\tau(T-U),\ F_0=L_0+\tau U,\ N=j-j_0\). Then \(D_0,F_0>0,\ |B|\ge D_0\), and the real part of (S7) is bounded below by
\[
 (F_0+.65N)^2-T^2+(j_0+N)^2g^2-2K+
 \zeta\delta(2K'-6iK/P)
 -\frac{\delta K}{D_0}(2|U'|+(j_0+N)|g'|).
 \tag{S8}
\]
The constant coefficient is \(>1/2\), the linear coefficient for \(j_0=2\) is \(>1\), and the quadratic coefficient is positive. See the reference output `modes/rows.json`. These tests include \(\delta=0\), both endpoints and both signs of the real angular branch. Thus \({\cal O}\ne0\).

**Holomorphic nonvanishing normalization.** Put \(h_1=1-2\mu_i\) on the future minus branch. Replace the first two divided jets everywhere by
\[
 a_0=h_1v_0,\qquad
 a_1=(p_1+b_0q_1,h_1q_1)^t,\qquad (p_1,q_1)^t=R_1v_0 .
 \tag{S9}
\]
This solves the first row identically. At synchrony it gives \(a_0=0,\ a_1=({\cal O},0)^t\), the shifted plus solution. Conversely a smooth minus divided germ there must have \(a_0=0\) since any nonzero multiple of \(v_0\) fails the compatibility test. Row one then gives just the free first component and higher rows invert. Away from synchrony \(a_0\ne0\), including the repeated exponent. Thus (S9) spans the exact admissible line, with no spurious zeros, through all exceptional rows. The symbolic verifier `modes/identities.py` checks (S7), (S9) and the two omission tests for both inward orientations.

Use real logarithms of positive \(w\) for the powers, and transport the two normalized germs to \(t=1/2\). The convergence estimate following (S6), followed by ordinary linear transport on compact subintervals, gives a holomorphic wedge on the open upper half-plane and locally across **every** real point, continuous jointly along the compact deformation. Its zeros on the closed half-plane are precisely radial matches. The preliminary seed in isolation would not give this conclusion.

For a compact frequency rectangle the choices are uniform as follows. Keep the two endpoint labels \(t_i=0,1\) fixed. At each the analytic factors \(K(r)\) and \(P_r\) have a common nonzero disk in the inward variable, by \(e<.1\), \(x\le.22\) and \(0\le\delta\le.03\). All numerators after removing the simple pole are jointly continuous in the real deformation parameter and holomorphic in frequency. There is no \(1/\delta\) in (S1). After (S9) all remaining positive-row denominators on the minus branch have real parts at least one on the rectangle, and on the plus branch at least one for every positive row. The same holds with a lower bound \(1/2\) for a sufficiently small enlargement below the real axis. The majorant therefore gives a common initial radius for the series and all coefficients vary continuously along the path. On the compact interval from this radius to the midpoint, the transport series converges uniformly by the exponential bound on its iterated integrals. These arguments prove joint continuity and holomorphy of the matching determinant even at the edge \(\delta=0\). Nonzero value of each transported column follows from nonzero germ and uniqueness. At \(m=0\) the two synchronous frequencies coincide, but there is just one future minus branch for each fixed sign, so no additional selection is required.

## Lemma S.7. Polynomial reversal of the radial spin

Take \(\delta>0\), real \(\sigma,\lambda\) on the radial pencil. The gauge below gives a conserved Hermitian form with determinant \(-\mathcal C\), where \(\mathcal C\) is independent of the radial point.

Put \(E=e/q\). Set \(u=a^2/e,\ v=M/Q,\ L_0=E(1+u),\ t_0=1+u-v^2=h Q^2L_0\) using event-unit constants. Use the charge-unit radius \(r'=r/Q,\ P=(r')^2-E,\ \nu=vr'-1\), and \(\mathscr D=\delta^2\widehat D/Q^2\). The polynomial variables in the spin table `modes/intertwiner.tsv` are
\[
 z=\mathrm i Q Z/k,\quad w=\mathrm i Q\omega-hQ^2 z,\qquad
 D_*=L_0\mathscr D,\quad
 \mathcal K=(L_0w+t_0z)P+(uL_0+Et_0)z .
\]
In particular \(uL_0+Et_0=L_0 k/Q^2\), so \(\mathcal K=\mathrm i L_0 H_i/Q\) at either root, for \(H_i=A_i\omega-a\Xi m\). Return briefly to the projected undivided entries \(u_1,u_2\) of S.1. Define
\[
 \mathscr D^{-1/4}(u_1,\mathrm i\sqrt{\mathscr D}\,u_2)^t
   =P^{-1/2}\begin{pmatrix}1&0\\\nu&P\end{pmatrix}\mathcal X .
\]
This change from \(Y\) is inverse triangular after the constant rescaling \(\operatorname{diag}(\sqrt{Q/\delta},\sqrt{\delta/Q})\). It preserves the two exponents. Put \(\varrho=r'\), with primes below denoting \(d/d\varrho\), and
\[
 f=\lambda P+vE-\varrho,\quad g=3[v(\varrho^2+E)-2\varrho]/2-2sz\nu,\qquad
 C=L_0[(D_*'/2+s\mathcal K)P-3\varrho D_*+2s z D_*].
\]
In charge units the upper and lower numerators in (S1) are \((g-f)/P,-(g+f)/P\). Thus the left side in the change of variables, called \(Y_Q\), satisfies
\[
 L_0 P D_* Y_Q'=A_{\rm raw}Y_Q,\qquad
 A_{\rm raw}=\begin{pmatrix} C & L_0^2(g-f)\\-L_0D_*(g+f)&-C\end{pmatrix}.
\]
Substitute the triangular matrix \(B=\left(\begin{smallmatrix}1&0\\\nu&P\end{smallmatrix}\right)\), using
\(A_{\rm raw}B=L_0 P(BA_s+D_*B')-L_0\varrho D_*B\). The result is \(D_*\mathcal X'=A_s\mathcal X\), where
\(A_s=\left(\begin{smallmatrix}\alpha&b\\ c_{\rm ent}&-\alpha\end{smallmatrix}\right)\) has entries
\[
\begin{aligned}
 \alpha&=[L_0(1+u)+E(u-1)v^2/2]\varrho-L_0v/2-L_0\lambda\nu
       +s[L_0Pw-(L_0u+t_0\varrho^2)z],\\
 b&=L_0[(Ev+3\varrho^2v-4\varrho)/2-\lambda P-2sz\nu],\\
 c_{\rm ent}&=(-3uvL_0+t_0v\varrho^2-4t_0\varrho)/2+\lambda(L_0u+t_0\varrho^2)-2sL_0\nu w .
\end{aligned}
\]
Here \(c_{\rm ent}\) is just the lower matrix entry. For the finite polynomial witness use the 1,153 rows of `modes/intertwiner.tsv` in the following explicit way. Start with four zero polynomials. For row
\((j,p_1,\ldots,p_7,c_*)\) add
\(c_*\varrho^{p_1}E^{p_2}u^{p_3}v^{p_4}w^{p_5}z^{p_6}\lambda^{p_7}\)
to entry \(j\) in zero-based row-major order. All exponents are nonnegative and \(p_1\le4\). Call the result \(N\). The following are rational polynomial identities, where conjugation negates \(z,w\) and leaves the other symbols unchanged.
\[
 \bar N=\operatorname{adj}N,\qquad A_-=\bar A_+,\qquad
 D_*N'-D_*'N+NA_+=A_-N,\qquad D_*(\det N)'=2D_*'\det N .
\]
The checks in `modes/spin.py` are coefficient-wise. They expand
\(D_*=(\varrho^2+Eu)(L_0-t_0\varrho^2)+L_0(1-2v\varrho)\),
multiply by convolution in the seven exponents, take the indicated derivatives and verify zero remainders. They include the triangular identity above and the same reversal with \((N,+,-)\) replaced by \((\operatorname{adj}N,-,+)\). Consequently \(N/D_*\) maps a positive-spin solution to a negative-spin solution, as does conjugation. Pair the results by the ordinary determinant, constant since the system has zero trace. Multiplying by \(i\) gives the Hermitian conserved form \(\mathcal X^\dagger (iJN/D_*)\mathcal X\), since \((JN)^\dagger=-JN\) for \(J=i\sigma_2\). Conjugate the form for negative spin. Its determinant is \(-\mathcal C\), with \(\mathcal C=\det N/D_*^2\) constant as a rational function. Evaluation at \(\varrho=0\) is therefore legitimate even though that point is outside the physical interval.

## Lemma S.8. A strict real determinant bound

Use local names \(j,Z,W,T,H,b\) in this lemma. For real \(\lambda\ne0,\ \sigma\) and integer \(m\), put
\[
 n=1/\lambda,\qquad j=m/\lambda,\qquad \tau=\delta\sigma/\lambda.
\]
Assume
\[
 -.625\le n\le .45,\qquad |j|\le1.35,\qquad |\tau|\le .045 .
 \tag{D1}
\]
Then \(16384\mathcal C/(\lambda^6 E^2)>.09\). For any proposed real match these hypotheses hold by (S4).

**Proof.** Distinguish two different coefficients,
\[
 u=a^2/e,\quad v=M/Q,\quad b=1+u,\quad f=b-v^2=h(a^2+e),\quad
 H_q=hq,\qquad H=f/E=b H_q.
\]
The relation for \(f\) follows from \(\eta M^2=q(1+\eta)(1-ha^2\eta)\) and \(\eta=e/a^2\). The term \(H_q\) appears in the frequency \(w\) of S.7, whereas \(H\) appears in the determinant. Interchanging them would lose a factor \(1+a^2/e\) in the coefficient bounds. Define
\[
 Z=-QP_R\Omega j/k+Q(a^2+e)\tau/k,\quad
 W=Q(\Omega j+\tau)-H_q Z,\quad z=|Z|,\quad X=16bWZ.
\]
In the notation of S.7 the two frequency variables \((w,z)\) of the spin table equal \(i\lambda W,i\lambda Z\). Their correlation gives
\[
 W=(QA_R/P_R)\tau-(k/P_R+H_q)Z .
\]
The 256-bit checker `modes/det.cpp` verifies the following bounds on the full geometry box by a \(128\times128\times64\) uniform cover in \(x,\delta,a\).
\[
 \begin{gathered}
  1.33\le v\le1.4075,\quad .022\le f\le.027,\quad .024\le H_q\le.029,\\
  z\le1.1,\qquad X\le U(z)=.53z-3.16z^2\le.023,\\
  |j|\ge.59\ \Longrightarrow\ z\ge.33,\qquad
  j=0\ \Longrightarrow\ z\le.016,\ X\le .0063 .
 \end{gathered}
\]
For the last implication use \(Z=Z_t\tau,\ W=(Q-H_q Z_t)\tau,\ Z_t=Q(a^2+e)/k\). In particular \(16WZ=X/b\le.02\).
Indeed \(X\le16b[(Q A_R/P_R)|\tau|z-(k/P_R+H_q)z^2]\) and the two prefactors are bounded by \(.53\) above and \(3.16\) below by the tests named `X envelope`. Completing the square gives \(U(z)\le .53^2/(4\cdot3.16)<.023\). Also \(b\ge1.33^2+.022>1.79\).

Write \(y=vn,\ w=v^2,\ p=1/w,\ t=y^2,\ l=3y-2,\ T=4-4y-3t\). Define
\[
 \begin{aligned}
 C&=-l[w(4-9t)+8t]+f[l(17t-4)+16pt(2-y)]+8f^2ptl,\\
 A_0&=-l[w(y(y(15y-46)-12)+24)+16(2-y)t],\\
 A_1'&=48-96y-120t+296ty-93t^2+pt(128-128y-224t)+256p^2t^2,\\
 A_2'&=-16pt(3t-8y+4+16pt),\\
 A&=A_0+fA_1'+f^2A_2'-128Hp^2t^2,\qquad A_z=256Hput,\\
 J&=256Hpt(4Hpt-ubT).
 \end{aligned}
\]
The normalized determinant is
\[
 \begin{aligned}
 F=\frac{16384\mathcal C}{\lambda^6 E^2}
 &= C^2-X(A-A_z z^2)+X^2(12-12y-5t-16WZ)\\
 &\quad +256b^2W^2n^2[E(T-16WZ)+4n^2]+Jz^2 .
 \end{aligned}
 \tag{D3}
\]
The exact replay `modes/det_identity.py` takes the \(r=0\) rows of the local intertwiner, rescales by \(\lambda^{-3}\) and checks the adjoint parity and determinant as Laurent polynomials in \(E,u,v,W,Z,n\). It reads the expressions for \(C,A,A_z,J\) from the C++ source. The equality checked is
\(16384\det(N(0)/\lambda^3)=[Eb(1+Eu)]^2 E^2 F\).
This follows equivalently by sending each monomial \(w^c z^d\lambda^m\) before division to \(i^{c+d}W^c Z^d n^{3-c-d-m}\) after division. The exponent is checked to be nonnegative for each retained monomial. The determinant has 672 nonzero Laurent coefficients. The \(E^2\) factor is retained throughout. For the interval check set \(H=b[.024,.029]\), with \(b=w+f\) depending on the current cell.

Set \(d=12-12y-5t-.02\). The interval tests give \(C>0,\ d>0,\ T>.02\). Thus
\[
 F\ge C^2+Jz^2+dX^2-(A-A_z z^2)X.
 \tag{D4}
\]
Here \(A_z\ge0\). To check (D4) use 16 equal intervals for \(v\), keeping the full enclosures of \(H\) and \(f\).

* For \(n\ge-.59\), subdivide \(-.84\le y\le.64\) into 2,048 equal intervals. On \(0\le z\le.2\), the tests give \(A-A_z/25>0\) and \(C^2-.023 A+\min(J,0)/25>0\). On 36 equal intervals covering \(.2\le z\le1.1\), check \(2dU(z)<A-A_z z^2\). The quadratic in \(X\) is decreasing up to \(U(z)\), so it suffices to check (D4) at that upper endpoint.
* For \(n<-.59\), subdivide \(-.88\le y\le-.78\) into 1,024 equal intervals. At \(m=0\), check \(J<0,\ A-A_z(.016)^2>0\) and \(C^2-.0063 A+J(.016)^2>0\). Otherwise \(|j|=|mn|\ge.59\), hence \(z\ge.33\) and \(X\le-1.5z^2\). The tests give \(A_{\min}=A-1.1^2 A_z>0\) and \(3A_{\min}+2J>0\). Thus \(F\ge C^2\). This split requires an integer azimuth.

For clarity, (D1) gives \(-.830425\le y\le .633375\) on the first range and \(-.8796875\le y<-.7847\) on the second. The overlapping test intervals cover the split at \(n=-.59\). On the nonaxial tail \(.53\le(3.16-1.5)z\) follows from \(z\ge .33\).

Shard \(i\) uses the geometry indices \(i\bmod 16,\lfloor i/16\rfloor\) modulo 16 in its first two coordinates. It uses the former index for \(v\) and the latter modulo 16 for both \(y\) grids. Each line contains the shard number, 4,096 geometry cells, 4,864 lower-bound tests and an enclosure in units \(10^{-12}\) of the smallest retained lower endpoint. A full cover uses 256 shards. The strict comparisons on intermediate signs are additional checks. The cover therefore checks 1,048,576 geometry cells and 1,245,184 lower endpoints. The final strict lower floor is checked on all 256 shards. The intermediate sign tests give the passage from those endpoints to \(F\) without interval division by \(Z\).

## Lemma S.9. The real flux condition

For \(\delta>0\), every proposed real match must satisfy
\[
  (\sigma-md_1)(\sigma-md_c)\le0. \tag{D2}
\]
Indeed the form in S.7 is nondegenerate and indefinite by S.8. If \(H_i=A_i\omega-a\Xi m\ne0\), the two Frobenius exponents at that end differ by \(1+2is\xi_i\), which has nonzero imaginary part. Each gives a convergent one-dimensional solution by the recurrence and majorant in S.6. For the plus exponent the second divided entry vanishes. For the minus exponent the second divided entry can be normalized to one since \(\mu_i\ne0\).

The plus-exponent vector at a detuned end is \((P,-\nu)^t/\sqrt P\) times \(\mathscr D^{1/2+is\xi_i}\) up to a nonzero factor and higher terms, by the extra zero in S.1. Using row-major \(N_0,N_1,N_2,N_3\), the contraction reduces by
\[
 8L_0[P\nu(N_0-N_3)+P^2N_2-\nu^2N_1]
 \equiv P\mathcal K[(D_*')^2-4\mathcal K^2]\pmod {D_*}.
\]
In fact the congruence is checked by exact division in `modes/spin.py`. The remainder is zero and the quotient has 204 monomials. The leading quadratic form has the sign of \(\mathrm i\mathcal K[(D_*')^2-4\mathcal K^2]\), because \(\mathscr D/D_*=1/L_0>0\). As \(\mathcal K=iL_0H_i/Q\), this gives \(-\operatorname{sgn}H_i\). For negative spin take the conjugate column for positive spin. The frequency and separation constant are real, so the conjugate is on the other spin with the same plus-exponent designation and the same real sign.

The cross pairing of the plus and minus solutions is constant. Near the end it has a convergent Laurent expansion times \(w^{-2is\xi_i}\). A nonzero leading Laurent degree would force divergence or vanishing in modulus, and degree zero with nonzero leading coefficient would oscillate without a limit. Thus the cross pairing vanishes. The two lines are independent and the determinant is negative, so the other line has opposite sign. The future choices at the two ends are opposite. Equality of their fluxes for a matched solution forces \(H_1H_c<0\) when both are nonzero. Finally \(H_i=\delta A_i(\sigma-md_i)\), so (D2) includes either zero by equality and uses no flux division at synchrony.

## Lemma S.10. The entire closed superradiant interval

There is no real match in (D2), including both thresholds and \(\delta=0\) in the scaled equation. In this lemma \(j=|m|\) and \(L=|\lambda|\).

For the whole closed interval between \(md_1,md_c\), including the scaled face, use the loop
\(t=(1-\cos z)/2,\ z=\tau_0+2.35\mathrm i,\ 0\le\tau_0\le2\pi\).
Here \(\Re r>.92\), and the only singularities of (S1) inside are the two labeled endpoints. A matching column is a common eigenvector for the local monodromies based in the gap by the convergent divided powers, even when the first jet shifts by one. The loop around both gives their product or its inverse up to conjugacy. Passing to the undivided column \(u\) preserves the modulus of its multiplier \(\rho\) since \(\sqrt{\widehat D}=(\sin z/2)\sqrt K\) returns and the fourth root costs a phase. The powers \(-s/2-\mathrm i\xi_1,\ s/2+\mathrm i\xi_c\) give
\[
  |w_0|=|\log|\rho||/(2\pi)=|\Re(\xi_c-\xi_1)|.
\]
Take the signed drift \(w_0=\log|\rho|/(2\pi)\) in (S3). Then the current is periodic on this eigenline.
To make the continuation precise, slit the disk bounded by the ellipse along disjoint arcs joining the two punctures to the outer boundary, and choose paths from the midpoint to the punctures along the real segment. A boundary loop in the twice-punctured disk, transported to the base point, is the product of the two small loops with these paths, in one order or the other and possibly reversed. This follows by contracting the boundary after removing small disks and opening along the two paths. The two monodromies have a common eigenline since that line is the matched solution. Each acts by the exponential of \(2\pi i\) times the inward exponent for a positive small loop, regardless of an integer shift in the first nonzero jet. Analytic transport along another path to the ellipse conjugates the product. The lift \(p_z=\sin z/2\) is obtained from the real interval at \(z=\pi/2\) by vertical continuation and then following the horizontal line. It is periodic and \(K\) stays off the negative axis by the same reasoning as in S.4. The fourth-root gauge changes the multiplier by a unit-modulus factor. For a solution on this eigenline,
\(v(\tau_0+2\pi)=\rho|\rho|^{-1}v(\tau_0)\),
as needed for the Hermitian current.

Specifically, take \(n=(-\epsilon b_t,\operatorname{sgn}\lambda,0)\), \(\epsilon=s\operatorname{sgn}m\) (either sign at zero), \(b_t=0,.40,.70\) for \(j=0,1,\ge2\) respectively. With \(W=1/\sqrt K,\ p_z=\sin z/2\), at the endpoint detuning \(md_i\) one has
\[
 A_3^p=C_0+\mathrm i\epsilon j f_i,\qquad A_1^p=\mathrm i TW-\epsilon j g_i,
 \qquad A_2^p=(\lambda+U)W,
\]
\[
 C_0=\tfrac32\cot z+\delta p_z(3K'/4K-3r/P_r),\quad
 f_i=\Omega_i\left[\frac{t-t_i}{p_z}\frac{r+i}{K}
             -\frac{2qP_i\delta p_z}{kP_r}\right],\qquad
 g_i=\frac{2Q(Mr-q)\Omega_i P_i}{kP_r}W.
\]
The drift there has magnitude \(j\Omega_i(1+c)/K_{\rm other}\). The ellipse certificate `modes/paths.cpp` tests the two strict inequalities \(n\cdot R_p>0\) and
\[
 (n\cdot R_p)^2>|S_p\times n|^2+w_0^2 |n|^2
\]
at both endpoints for either sign of \(\lambda\) and either \(\epsilon\). In detail write \(\tau=\operatorname{sgn}\lambda,\ \beta=b_t,\ h_i=\Omega_i(1+c)/K_{\rm other}\) and put
\[
\begin{aligned}
 D_n&= L\Re W+\tau\Re(UW)+\epsilon\beta\Im(TW)+\beta j\Re g_i,\\
 V_n&= \Im C_0+\epsilon j\Re f_i,\\
 B_n&= \Re(TW)+\epsilon[\beta(L\Im W+\tau\Im(UW))-j\Im g_i].
\end{aligned}
\]
Substitution into (S3) gives exactly \(D_n>0\) and
\[
 D_n^2-(1+\beta^2)(V_n^2+j^2h_i^2)-B_n^2>0,
\]
because \(S_p\times n\perp n\). The first half-loop uses 512 equal closed intervals in \(\tau_0\in[0,\pi]\) and the elementary identities with \(b=2.35\)
\[
 \frac{t}{p_z}=\frac{\sin\tau_0+i\sinh b}{\cosh b+\cos\tau_0},\quad
 \frac{t-1}{p_z}=\frac{-\sin\tau_0+i\sinh b}{\cosh b-\cos\tau_0},\quad
 \Im\cot z=-\frac{\sinh b\cosh b}{\sinh^2 b+\sin^2\tau_0}.
\]
Reflection into the second half conjugates \(t\), takes \(p_z\) to \(-\bar p_z\) and \(C_0,f_i\) to \(-\bar C_0,-\bar f_i\). Thus the reflected tests are the first tests with \(-\epsilon\). The pointwise checks start with the following values at the indicated tilt.
\[
 \begin{array}{c|c|c|c}
 j&\beta& L\text{ for }\tau=-1& L\text{ for }\tau=1\\\hline
 0&0&1.83&2.63\\
 1&.40&1.74+g_*&2.45\\
 2&.70&2.27+.90g_*&2.27+.90g_*
 \end{array}
\]
These values are below or equal to the S.5 bounds (with the gains), since \(|\sigma|\le .21j\) in (D2). At tilt .70 the same test succeeds for the homogeneous increment \(j=1,L=.65\), omitting \(C_0,TW,UW\). This test is independent of \(\tau\). Raising \(L\) alone by one adds a matrix whose smaller eigenvalue is \(\Re W-\beta|\Im W|>0\) by the test \(\Re W>|\Im W|\). Consequently the positive matrices add along the entire tail and at fixed \(j\).

For interpolation, assign the signed drift \(\Re(\xi_c-\xi_1)\). A change of sign of the drift has no effect on the two eigenvalues by orthogonality. Hold the candidate **value** of \(\lambda\) fixed between the two endpoint tests, both of which cover that value. All matrix entries in (S3) are now affine functions of the real detuning, including the signed drift. Positivity on the interval follows by convexity. At \(m=0\) it is a single point. For the actual drift the current must increase strictly on a nonzero solution, which contradicts periodicity. This proves the claimed exclusion including the entire synchronous boundary.

## Lemma S.11. The scaled face

At \(b=\delta=0\) the matching determinant has no zero for \(\Im\sigma\ge0\). To prove this we use the constant values of \(A,K,\Omega,U,T,k,q,Q,M\) at \(r=c=1\). Take \(t=(1-\cos z)/2,\ 0<z<\pi\) on the real segment. In S.4 one has \(W=1/\sqrt K\), \(G_1=0\), \(g_1=-2Q(M-q)\Omega/(k\sqrt K)\), and \(C_0=\tfrac32\cot z\). The transformation \(u(z)\mapsto\sigma_3u(\pi-z)\) accompanied by \(m\mapsto-m,\ s\mapsto-s\) preserves the equations. Indeed the derivative sign and conjugation by \(\sigma_3\) leave the transverse coefficients unchanged, and the changed diagonal equals its negative under reflection. The quantities \(\xi_i\) change sign when the horizon labels are exchanged and \(m\) is reversed. Thus \(\mu_i\) remains unchanged, the future power and extra zero are carried to the opposite end, and \(\lambda_*\) still obeys the bounds depending only on \(j\). It suffices to treat positive spin. Its diagonal is
\[
 f=\alpha_0\cot z+I_0\csc z,\quad
 \alpha_0=3/2-2\mathrm i\Omega m/K,\qquad I_0=2\mathrm i A\sigma/K .
\]
The off-diagonal product is \(H_m=((\lambda_*+U)^2+(\mathrm i T+g_0m)^2)/K\), \(g_0=-2Q(M-q)\Omega/k\). Write \(D_m=H_m-\alpha_0^2\). The limiting tests in `modes/paths.cpp` use \(-.30<U<0,\ 0<T<1.45\), negative magnitude at least \(1.73\) or positive at least \(2.27\) from (S5), and give
\[
 \Re H_m>2.45,\quad \Re D_m>.20+.45 j^2,\quad
 |\Im D_m|\le.12 j,\quad |\Im\sqrt{D_m}|<.09.
\]
Indeed the minimum of \((\lambda_*+U)^2\) is bounded below by the smaller of the two squared endpoint magnitudes, and the quadratic coefficient of \(\Re D_m\) is \(g_0^2/K+4\Omega^2/K^2>.45\). The imaginary coefficient is \((2Tg_0+6\Omega)/K\) of absolute value \(<.12\). Since \(|\Re\sqrt{D_m}|\ge\sqrt{\Re D_m}\), for \(j>0\) the imaginary part of the square root is at most \(.12/(2\sqrt{.45})<.09\), and for \(j=0\) it vanishes.

In particular the first component determines the spinor and satisfies \(u_1''=(f'+f^2+H_m)u_1\). Removing \(t^{(1-\alpha_0-I_0)/2}(1-t)^{(\alpha_0-I_0)/2}\) gives Gauss parameters
\[
 a_0,b'_0=\tfrac12-I_0\pm\mathrm i\sqrt{D_m},\qquad C_0=\tfrac32-\alpha_0-I_0.
\]
For completeness, write \(p=t(1-t),\ n=\alpha_0(1-2t)+I_0,\ f=n/(2\sqrt p)\). Then
\[
 p\,\partial_t^2u_1+(p'/2)\partial_tu_1
 =[(n^2-np')/(4p)+n'/2+H_m]u_1.
\]
Let \(g=(1-\alpha_0-I_0)/(2t)-(\alpha_0-I_0)/(2(1-t))\). Subtracting the potential from \(p(g^2+g')+(p'/2)g\) gives \(-a_0 b'_0\), and \(2pg+p'/2=C_0-(1+a_0+b'_0)t\), giving the stated Gauss equation. These powers are the undivided first-component weights from R.5. For \(y=\Im\sigma\ge0\), \(\Re C_0=2Ay/K\) and \(C_0=0\) requires \(y=0\) and \(A\sigma=m\Omega\), exactly the event synchronous point already treated in S.10. Thus in the remaining region \(C_0\notin\{0,-1,-2,\ldots\}\). The analytic divided solution at zero is a multiple of
\[
 {}_2F_1(a_0,b'_0;C_0;t)=
 \sum_{n\ge0}\frac{(a_0)_n(b'_0)_n}{(C_0)_n n!}t^n
\]
by the coefficient recurrence, where \((a)_n\) denotes the rising factorial. The multiple must be nonzero, since \(u_1\equiv0\) forces the other component to vanish by \(H_m\ne0\).

The limiting value at one of
\((1-t)^{a_0+b'_0-C_0}{}_2F_1(a_0,b'_0;C_0;t)\)
is
\[
 \frac{\Gamma(C_0)\Gamma(a_0+b'_0-C_0)}
      {\Gamma(a_0)\Gamma(b'_0)}\ne0 .
\]
To verify this without an assumption about integral exponent differences, put \(a=a_0,\ b=b'_0,\ c=C_0\) locally. Substitution and the normalized recurrence at zero give Euler's transformation
\[
 (1-t)^{a+b-c}{}_2F_1(a,b;c;t)={}_2F_1(c-a,c-b;c;t).
\]
For \(A'=c-a,\ B'=c-b\), first suppose \(\Re c>\Re B'>0\), \(\Re(c-A'-B')>0\). Integrate the binomial series for \((1-ut)^{-A'}\) against \(u^{B'-1}(1-u)^{c-B'-1}\,du\) on \([0,1]\), divided by the beta integral with the same exponents. At \(t\uparrow1\) domination follows from the real-part conditions and the integral equals
\(\Gamma(c)\Gamma(c-A'-B')/(\Gamma(c-A')\Gamma(c-B'))\).
The series at one is locally normally convergent in \(\Re(c-A'-B')>0,\ c\notin\{0,-1,\ldots\}\). Indeed its consecutive coefficient ratio has modulus at most \(1-(1+\epsilon)/n\) for large \(n\), on each compact set with real part \(>2\epsilon\), by expansion of \((n+A')(n+B')/((n+c)(n+1))\). This estimate also applies as a recurrence inequality to terminating series. The identity extends by analytic continuation in the parameters on this connected region, so it includes positive integral differences. Here \(\Re(a+b-c)=1+2Ay/K\ge1\) and both denominator arguments have real part \(>.41\). The gamma function has no zeros (for instance by the locally convergent product for \(1/\Gamma\)), and these arguments avoid all poles. The displayed limit is consequently nonzero. Boundedness of the divided component at one would instead make that limit zero. This proves S.11.

## Lemma S.12. Homotopy of the matching determinant and conclusion of Theorem R

Finally (S2) confines every radial zero of the fixed pencil family to
\[
  X+y < \frac{1.25+.45|\lambda_*|+.35j}{1-.45p}.
\]
Indeed \(L\le|\lambda_*|+pX\). Denote the right side by \(B\). On the closed rectangle
\[
 \{|\Re\sigma|\le B+1,\quad 0\le\Im\sigma\le B+1\}
\]
the wedge of the two solutions at \(t=1/2\) given by S.6 is jointly continuous in the deformation, holomorphic in a neighborhood for each fixed parameter, and vanishes exactly at matches. The top and sides are free of zeros by this bound. The bottom is free of zeros by S.9–S.10 at every positive gap and by S.11 at the remaining face. Compactness gives a positive minimum of the modulus on the boundary times the path. By uniform continuity, partition the parameter interval into finitely many steps such that the change in the wedge at a step is smaller than that minimum on the boundary. Rouché's theorem on each step preserves the number of zeros counted with multiplicity. Equivalently, the straight interpolation between two successive boundary loops avoids zero and the argument principle computes their common winding. At the final parameter the number is zero by S.11. Hence the supposed joint zero at the initial parameter cannot exist, even if the angular eigenvalue has nontrivial Jordan blocks. No deformation of an angular eigenbranch is required. This argument excludes zeros in the stated half-plane and gives no numerical depth for a resonance-free strip below it.

To finish, take the highest nonzero Fourier radiation coefficient of any proposed smooth polynomial mode in the extended product. Lemmas R.1–R.5 and S.1–S.2 produce a separated match if the coefficient is nonzero in the gap, and S.2 eliminates a coefficient supported in the collars by its flat traces. The same proof applies to the conjugate systems. Fourier uniqueness on the punctured sphere, smoothness of the rotated polar components and descent in the finite polynomial degree prove the full assertion of Theorem R.

## Verification of the finite inequalities in Theorem R

The source and exact coefficient data for this chapter are in `modes/`. The angular estimates, propagation, endpoint algebra, spin polynomial identities, and Gauss reduction use rational arithmetic and exact polynomial operations. The path, determinant, and indicial checks use outward-rounded Arb/Acb operations at 256-bit working precision. Comparisons are strict on closed input boxes. Every unresolved comparison is either subdivided by the following rule or causes the program to return failure. None of the counts depends on sampling isolated geometry points.

**Lemma S.13 (path cover).** Successful completion of all 16 shards of `modes/paths.cpp` verifies S.4, S.10 and the limiting constants of S.11, with the full label ranges used in these lemmas.

**Proof.** Split \((x,\delta,a)\) into \(2\times8\times2\) equal boxes, assigned by indices \((i\bmod 2,\lfloor i/2\rfloor,k)\) for shard \(0\le i<16\) and \(k=0,1\). Each box starts with 1,794 contour indices, the 1,282 spiral intervals including tails and the 512 half-loop intervals. At any node the common geometry check validates positivity, horizon bounds and, for cells meeting \(\delta=0\), the limiting constants. The last condition is exactly radial-gap index zero. If any geometry check is inconclusive, pass every pending index to all eight children, bisecting every geometry coordinate. Otherwise test all pending indices there. Pass each inconclusive index, and only those, to all eight children. At depth three the grid is \(16\times64\times16\) and all remaining tests must succeed.

Fix one contour index. By induction the nodes where it succeeds cover its initial geometry cell, since a parent with that index pending either settles the whole cell or passes the index to every child. Hence coarser successful enclosures cover all finer cells within them. Each success on a grid \(n_x\times n_y\times n_x\) counts once as an actual interval enclosure and contributes \((16/n_x)^2(64/n_y)\) to the check of covered fine cells. The resulting total is \(16,384\cdot1,794=29,392,896\) fine-grid cells counted with contour index. For a common geometry check that succeeds, the alternate expressions \(q=x[1-h(1+x+x^2+a^2)]-a^2\) and \(M=(1+x)[1-h(1+x^2+a^2)]/2\) follow by multiplying by \(1/h\). Likewise \(-Q/r+e(Mr-q)/(QrP_r)=U\). Thus the stored coefficient enclosures apply to the formulas in the proofs. The recorded minima include successful tests at partially refined nodes, and give conservative bounds. They are reported separately for the spiral inequalities, the ellipse tests at the starting labels and the homogeneous tail increment. Every test used to accept a leaf is strictly positive in the indicated orientation. This proves the claimed implication.

The contour index parametrizes the auxiliary radial paths. The frequency rectangle in S.12 is covered analytically by (S2) on three edges and S.9–S.11 on the real edge, including the two labeled endpoints at zero width.

**Other finite checks.** The \(12\times12\times24\) geometry subdivision of `modes/rows.cpp` in \(x,a,\delta\) checks 41,472 row bounds and 13,824 linear tail coefficients for S.6, with the collision estimates on the same cells. The determinant check and its coverage are given in S.8. The algebra of R.1–R.4 uses 551 exact FLINT equalities and nine nonzero controls, and R.5 uses 640 Arb inequalities. The exact replay also changes the coefficient \(H\) back to \(H_q\), halves a term of \(A\), and corrupts one reversal polynomial coefficient, in separate temporary copies. Each must fail the corresponding mathematical identity check. These tests complement the row sign and omitted-term controls. They do not check the analytic arguments.

**Offline reconstruction.** Run `python3 -B verify.py --jobs 2` in the extracted directory with the dependencies in README.md. Add `--instrument` to run the C++ sweeps under address and undefined behavior sanitizers with signed overflow traps. Distribution libraries and the Python runtime are outside that instrumentation. The short option `--mode quick` checks the records and symbolic generation without compiling the programs.

**Recomputed values.** The reference outputs on x86-64 use FLINT 3.0.1. The minimum reported lower bound in (D3) is \(0.095439583380\). The path run accepted 1,392,056 adaptive enclosures covering all 29,392,896 indexed fine cells. The three reported lower bounds in the order of S.13 are \(0.000001659153,\ 0.000000029563,\ 0.565161784201\). These lower bounds measure slack in the interval tests. They do not determine a spectral gap. The two builds and two machines exercise the same implementation. Independent point checks and any comparison with quasinormal-mode numerics have a separate evidentiary role and enter none of the proofs above.

# Independent checks of the separated equations

## B.1. A second implementation of the sign tests

We use Python with Arb and Acb at 320 bits in independent/arb_check.py. This implementation reads no files. The inputs shared with the proof are the mathematical equations, normalizations and test inequalities. Its geometry starts with the four horizon roots, using their power sums to obtain \(h,M\) and their product to recover \(Q^2+a^2\). The six triples \((x,c,a)\) are
\[
 (.21,1.01,.20),\quad (.215,1.02,.205),\quad (.22,1.03,.21),\quad
 (.22,1.01,.20),\quad (.21,1.03,.21),\quad (.215,1,.205).
\]
The last point tests the continuous face in the scaled equations.

At each triple, take \(\omega=m\Omega+\tau\lambda\) for six real triples
\[
 (m,\lambda,\tau)=(0,-1.602,.041),\ (1,-1.61,-.044),\ (-1,2.63,.011),\
 (2,2.27,-.02),\ (-7,-5.6,.01),\ (8,7.5,.015).
\]
In the normalized polynomial system \(D u'=A u\) for the spin map, the entries of the quartic matrix \(J\) give twenty unknown complex numbers. Form the four coefficient rows of
\[
      D J'-D'J+JA-\overline A J=0
\]
at the eight nodes \((2j-7)/3,\ 0\le j<8\). Append the nonzero detuned event normalization of S.7. For this \(33\times20\) system \(Bv=b\), solve \((B^*B)v=B^*b\) by ball arithmetic and require each original residual ball to contain zero. Independently evaluate
\(16384\det J/(D^2 E^2\lambda^6)\) at 0 and 2, check positivity of the real part, agreement and containment of zero in the imaginary part, and require radii below \(10^{-40}\). All 36 evaluations of the recovered invariant agree with the expanded expression. Interchanging \(f/E=(1+u)hQ^2\) with \(hQ^2\) in that expression gives disjoint balls in every case. The latter coefficient does belong in the separate frequency shift \(W\). This test distinguishes the two normalizations without loading a polynomial witness. Residual inclusion alone would not prove the polynomial identity. S.7 supplies the exact check.

For each geometry the second implementation also tests 16 collision bounds and 16 first-jet bounds from the indicial system, using a local series and the incompatible left eigenvector. The loop test forms both principal minors of the shifted Hermitian matrix at 128 angles, two ends, both azimuthal signs and eight angular tests. The spiral test recovers the affine dependence on frequency, azimuthal number and separation constant by subtraction of the zero input. It checks four sign inequalities at 193 nodes. The face adds eight Gauss parameter tests. The full machine-readable counts and rounded minima are in independent/arb.json. These are point checks. The interval covers and chamber reductions in S.3–S.12 carry the continuous argument.

## B.2. Coupled quasinormal frequencies

In independent/qnm.py we use the positive signed equations with \(m=2\). Use \(v=\cos\theta\), \(B=(1-v^2)(1+ha^2v^2)=V^2\), \(L=v^2+\eta\), and \(P=r^2-e\) as in R.4. The angular shooting column is \((y_1,Vy_2)\) for \(\mathcal A y=\lambda y\). Indeed \(\partial=G_\theta\partial_\theta=-V\partial_v\). Differentiating this column and multiplying by \(BL\) gives the polynomial matrix
\[
 \begin{pmatrix}
  C & E-G-\lambda L\\
  B(\lambda L-E-G) & B'L/2-C
 \end{pmatrix},\qquad C=VLt_0,\quad E=LH_t,\quad G=-Lt_1 .
\]
In the physical radius variable the radial shooting column is \(D_{\rm BL}^{-1/4}(U_1,i\sqrt{D_{\rm BL}}U_2)\) from (R3), proportional to \((Y_1,\delta Y_2)\) in event units. For \(Z=(a^2+e)\omega-2a\Xi\) and \(H_\omega=(r^2+a^2)\omega-2a\Xi\), multiply its equation by \(D_{\rm BL}P\). The upper diagonal entry is \(P(D_{\rm BL}'/2+iH_\omega)+D_{\rm BL}(2iQ^2Z/k-3r)\), the lower its negative. The upper and lower off-diagonal entries are \(P(T-U-\lambda-iB_2Z)\) and \(D_{\rm BL}P(-T-U-\lambda+iB_2Z)\), directly from (S1) and the radial rescaling. Thus both problems have polynomial form \(D u'=A u\), with the corresponding cleared scalar \(D\). At the radial ends use powers \(-\mu(r_+),\mu(r_c)\) in the rescaled components with
\[
 \mu(r_i)=\tfrac12+i((r_i^2+a^2)\omega-2a\Xi)/D_{\rm BL}'(r_i).
\]
The powers in the angular coordinate \(\cos\theta\) at \(-1,1\) are \(3/4,7/4\). For each end substitute a step of signed length \(s\) by \(r=r_i+s w\), and expand \(D(r_i+s w)=\sum D_jw^j\), \(s A(r_i+s w)=\sum A_jw^j\). Choose the indicated indicial vector and march \(w^\nu\sum v_nw^n\) to \(w=1\) using
\[
 ((\nu+n)D_1-A_0)v_n=
       \sum_{j=1}^n(A_j-(\nu+n-j)D_{j+1})v_{n-j}.
\]
Ordinary Taylor continuation uses \(nD_0\) on the left with the subscript of each polynomial coefficient on the right reduced by one. The two matching functions are wedges at the midpoints divided by the product of the two maximum component sizes. We iterate a two-complex-variable Newton update with real forward differences of step \(10^{-12}\), recomputing the normalizations. This is a numerical approximation to the Jacobian at a zero. The normalization is generally nonholomorphic away from a zero.

Arithmetic uses 512 bits. Eight iterations at order 54 and two at order 86 must agree in both unknowns to \(10^{-16}\), and both normalized residuals at order 112 must have magnitude below \(10^{-22}\). We take midpoints between iterations. These tests are empirical convergence checks. The tests in independent/qnm.py alone do not control the tails or Newton basins. Lemma B.3 separately encloses the zeros and none of these numbers enters an exclusion proof.

For a direct comparison use [Sarkar et al., Tables II and III, p. 24](https://arxiv.org/pdf/2611.09606v2#page=24), a public preprint. The parameters are \(M=1,\ a=.2,\ Q=.4\), with de Sitter radius \(L_{\rm dS}=h^{-1/2}\). These are outside our stability box. Here \(t_{\rm BL}=t_{\rm table}/\Xi\) and the phase is \(e^{-i\omega t_{\rm BL}+im\phi_{\rm BL}}\), so the table frequency is \(\omega/\Xi\). Omitting the conversion gives errors exceeding \(10^{-5}\) in all four cases.

| Branch and radius | Computed frequency in table time | Absolute error against the spectral column |
|---|---|---|
| Gravity 15 | \(0.3899360724311-0.0842270829433i\) | \(4.35\,10^{-10}\) |
| Gravity 20 | \(0.3988405638050-0.0861933965289i\) | \(5.10\,10^{-10}\) |
| EM 15 | \(0.4892547363877-0.0900722511191i\) | \(1.62\,10^{-9}\) |
| EM 20 | \(0.5007485985920-0.0925178382662i\) | \(1.43\,10^{-9}\) |

The quoted errors use the tabulated precision. The difference between the table separation parameter and the computed one agrees empirically with \(Mhe/Q\) to \(7\,10^{-9}\), where \(e\) is the auxiliary constant of Theorem R. The raw reference frequencies, a separate test of this offset and the two computed complex parameters appear in independent/qnm.json.

For the first three block points above, we instead seed with
\(\omega=2\Omega+(1.24-.17i)(c-1),\ \lambda=3.59\). In event units, in the unshifted Boyer–Lindquist chart, the corresponding frequencies rounded to thirteen decimal places in order are
\[
 0.3977788047484-0.0017253587266i,\quad
 0.4152983149704-0.0033861961727i,\quad
 0.4323802057460-0.0049845291144i.
\]
Their imaginary parts are negative. We make no inference from this small sample to a spectral gap or to reconstruction of a metric perturbation.

## Lemma B.3. Validated matching zeros for the seven cases

For each of the seven geometries and branch choices of B.2 there exists a locally simple common zero of the angular and radial wedges in the lower half-plane. In the frequency convention of the code, each complex coordinate differs from the corresponding printed center of independent/enclose.json by less than \(1.001\,10^{-55}\). The four comparisons after conversion to table time have errors below \(1.62\,10^{-9}\) relative to the printed spectral values. This result is about the separated boundary problems. It gives neither physical reconstruction nor a lower bound for any gap.

**Proof.** The independent/enclose.py calculation uses 896-bit ball arithmetic. The guesses of B.2 are refined to exact dyadic points by taking midpoints. The guess and refinement have no role in the validity test except to supply a center \(z_0=(\omega_0,\lambda_0)\). For block points the radii are given exactly. In the other cases opposite signs at the interval ends and a derivative of fixed sign bracket each radius. The event root has positive derivative, the cosmological one negative derivative. The positive constant term and negative leading coefficient then force a negative root and another positive root below the event root, exhausting the quartic. We check \(0<e<r_+^2\), so the additional radial denominator stays positive. The angular factors \(1+ha^2\cos^2\theta\) and \(\cos^2\theta+e/a^2\) are positive.

We give the tail estimates because testing a truncated determinant near zero can be misleading. In the notation of B.2 let \(m_0\) equal one for a first step and zero for continuation. It is the order of the scalar derivative coefficient \(D\) at the step origin. Use \(\nu=0\) on ordinary steps. At the ends the lower-left coefficient vanishes. At the left end the lower diagonal equals \(\nu D_1\) and we choose the vector \(((A_0)_{12}/(\nu D_1-(A_0)_{11}),1)\). At the right end the upper diagonal equals \(\nu D_1\) and the vector is \((1,0)\). For the angular system these ratios of diagonal to \(D_1\) follow by using \(B'(\pm1)=\mp2\Xi\) for \(B=(1-v^2)(1+ha^2v^2)\). The selected diagonal contributions are \(3\Xi/2\) on the left and \(-7\Xi/2\) on the right, each times \(1+e/a^2\) before step scaling. The radial ratios follow immediately from the vanishing of the horizon polynomial. This justifies the exact cancellations even when interval evaluation gives a small nonzero radius.

Take \(N=395,\ \rho=.54\) and the norm \(\|(u,v)\|=\max(|u|,|v|/s)\), with \(s=1/128\) on the three block radial problems and \(s=1\) elsewhere. Use its induced matrix norm. At each step the checker requires
\[
\begin{aligned}
 \sum_{j=1}^{L}\rho^{-j}
 \left(\frac{\|A_{j+m_0-1}\|}{N+1}
       + |D_{j+m_0}|\left(1+\frac{|\nu|}{N+1}\right)\right)
 &< |D_{m_0}|\left(1-\frac{|\nu|}{N+1}\right)
             -\frac{m_0\|A_0\|}{N+1}.
\end{aligned}
\]
Here \(L\) bounds all lags in the recurrence, and absent coefficients vanish. We halve a proposed step until this holds, and require the finite continuation to reach the midpoint from each side. All positive-index matrices up to \(N\) are inverted with nonzero denominator checks. For \(n>N\) divide the recurrence by \(n\). The right side of the inequality bounds the minimum expansion of the current coefficient matrix from below by the reverse triangle inequality. This matrix is \(((n+\nu)D_{m_0}I-m_0 A_0)/n\). The summands on the left majorize the operator norms of the other terms after multiplying by \(\rho^{-j}\). With \(T\) an upper bound for the sum of norms of the last \(L\) retained vectors, induction gives \(\|v_{N+j}\|\le T\rho^j\) for all \(j>0\). The bound holds already for \(1-L\le j\le0\). We add a complex box of component radius \(T\rho/(1-\rho)\) to each value at \(w=1\). This proves convergence and encloses the inputs of the next step.

Use the two **unnormalized** wedges \(F\) of the resulting columns. Every occurrence of a singular first step uses the same signed step from the same endpoint in each evaluation for a fixed geometry. The code checks this by the halving counts. Thus the choice of unit leading coefficient in the first step variable fixes the same germ throughout. Ordinary step partitions may differ by uniqueness. On the closed polydisk of radius \(R=10^{-20}\) about \(z_0\), the same uniform tail estimates and finite denominator checks prove holomorphy in its interior and continuity up to its boundary by uniform convergence. Let \(M\) bound the maximum norm of \(F\) there. This uses a single interval evaluation over enclosing complex squares for both parameters, including all step errors.

Set \(h_0=10^{-78},\ r_0=10^{-55}\). Form the exact two-column secant matrix \(B\) from \((F(z_0+h_0 e_j)-F(z_0))/h_0\), enclosing it by three further ball evaluations. Require its determinant to exclude zero. The following test uses the maximum norm on the parameters and the sum of absolute matrix entries as an upper bound for the operator norm.
\[
 \|B^{-1}F(z_0)\|+
 \|B^{-1}\| M
 \left(\frac{4r_0 h_0}{R^2(1-h_0/R)}+
             16(r_0/R)^2\right)<r_0/4 .
\]
Indeed each Taylor coefficient of total degree \(k\) is bounded by \(M R^{-k}\) by Cauchy's formula in the two variables. The error in one secant column is bounded by \(Mh_0/(R^2(1-h_0/R))\). In radius \(2r_0\) the terms of degree at least two have sum bounded by \(4M(2r_0/R)^2\), using \(\sum_{k\ge2}(k+1)x^k\le4x^2\) at \(0\le x\le.1\). Thus \(z\mapsto z-B^{-1}F(z)\) maps the double disk into the disk of radius \(r_0/4\) about \(z_0\). On the closed disk of radius \(r_0\) its derivative in each unit vector direction has norm at most \(1/4\) by the one-variable Cauchy estimate along that direction, subtracting \(z_0\). The contraction theorem gives a unique fixed point there. The derivative bound also makes \(B^{-1}F'\) invertible at it.

All seven tests pass. The checker uses the interval bounds before rounding the two displayed error ratios in the JSON record. Each printed center is checked within \(10^{-62}\) of its exact dyadic value. The comparison with the four reference frequencies includes the disk radius and division by \(\Xi\), and every frequency disk lies strictly below the real axis. The existence statements refer to distinct labeled problems or disjoint disks. We make no completeness claim about nearby overtones. \(\square\)

# Independent published-frequency check on the zero-spin subfamily

[Cardoso, Costa, Destounis, Hintz and Jansen, Phys. Rev. Lett. 120, 031103 (2018)](https://doi.org/10.1103/PhysRevLett.120.031103) study a neutral massless scalar on Reissner–Nordström–de Sitter. We compare directly with two entries of [Table I, p. 8 of the authors' version](https://arxiv.org/pdf/1711.10502#page=8), at \(\Lambda M^2=0.06,\ Q/Q_{\max}=0.996\). Write \(\omega/\kappa_-=-i\gamma\), where \(\kappa_-\) is the positive Cauchy-horizon surface gravity. The frequency convention is \(e^{-i\omega t}\).

| Angular sector and table branch | Published \(\gamma\) | Independently enclosed \(\gamma\) |
|---|---|---|
| \(\ell=0\), near-extremal | 0.8539013779 | [0.85390137792444255270, 0.85390137792444255271] |
| \(\ell=1\), de Sitter | 1.5003853731 | [1.50038537313758771884, 1.50038537313758771885] |

Both enclosures agree to all ten printed decimal places. The second entry is the purely imaginary, subdominant mode in its sector. The comparison tests the horizon choices and frequency scaling for a charged black hole in the \(a=0\) subfamily. Its spin, parameters and scalar field differ from the coupled gravitational–electromagnetic problem on the finite-spin near-Nariai block. This calculation supplies no mode bound on that block.

## Radial problem

Set \(M=1\) and \(D=r^2-2r-r^4/50+Q^2\). The static metric is \(-fdt^2+dr^2/f+r^2d\Omega^2\) with \(f=D/r^2\). The root \(r_e\in(1,2)\) of \(D'=0\) is the local minimum by \(D''>0\) there. Thus \(Q_{\max}^2=2r_e-r_e^2+r_e^4/50\) corresponds to the inner and event horizons meeting. Use \(Q^2=(249/250)^2 Q_{\max}^2\). Bisection brackets the three positive roots \(r_-,r_+,r_c\) in \((.8,1),(r_e,2),(5,6)\), respectively. The sign changes and the negative sum of the three roots for the remaining fourth root give a complete list. The code checks the derivative signs and uses \(\kappa_i=|D'(r_i)|/(2r_i^2)\).

Inserting \(e^{-i\omega t}Y_{\ell m}R(r)\) into the scalar wave equation, using \(\sqrt{|\det g|}=r^2\sin\theta\), gives
\[
 (DR')'+(\omega^2 r^4/D-\ell(\ell+1))R=0 .
\]
An alternative radial unknown \(rR\) has the same horizon exponents since the radii are positive. Write \(\nu=\kappa_-\gamma\). With \(dr_*/dr=1/f\), the advanced event solution has phase \(e^{-i\omega r_*}\) and the retarded cosmological solution has phase \(e^{i\omega r_*}\). At either end this selects a regular power series times \(|r-r_i|^{e_i}\) with \(e_i=-\nu/(2\kappa_i)\). The code brackets \(\nu/\kappa_+\) and \(\nu/\kappa_c\) strictly between consecutive integers on each whole final frequency interval. Thus the local solutions with leading coefficient one are unambiguous and vary continuously there. Both are real.

## Two-sided series calculation and tail proof

Use a signed step \(h\) and put \(r=r_b+ht\). For \(A=D^2\) and \(C=h^2(-\nu^2 r^4-\ell(\ell+1)D)\) the equation becomes
\[
 A R_{tt}+\tfrac12 A_t R_t+C R=0 .
\]
At a horizon \(k=2,\ e=e_i\) and \(D(r_b)=0\) exactly. Elsewhere \(k=0,\ e=0\). Thus \(A\) starts at degree \(k\). Expand \(R=t^e\sum_{n\ge0}a_nt^n\) with \(a_0=1\) at a horizon, and otherwise \(a_0=R(r_b),\ a_1=hR'(r_b)\). The change to \(t^e\) only rescales the end solution by a positive constant. Equating powers and using \(A_2e_i^2+C_0=0\) at a horizon gives
\[
 A_k n(n+2e-1+k/2)a_n
 =-\sum_{j=1}^{8-k}
 \left[A_{k+j}(n-j+e)(n-j+e-1+(k+j)/2)+C_{k+j-2}\right]a_{n-j}.
\]
Missing coefficients are zero. Begin at \(n=1\) or \(n=2\), respectively. The first steps are \(0.018\) and \(-0.2\). Each ordinary step advances by a tenth of the current distance from the starting horizon with the same direction, shortening the last step to end at \(11/4\). There are 79 steps in total per determinant.

For \(N=90,\ \rho=4/5\) each step checks
\[
 \sum_{j=1}^{8-k}\rho^{-j}
 \left[|A_{k+j}|(1+(|e|+8)/N)^2+|C_{k+j-2}|/N^2\right]
 < A_k(1-(2|e|+1)/N).
\]
The right side is strictly positive. For \(n>N\) the left summands majorize the absolute recurrence coefficients times \(\rho^{-j}/n^2\), and the right side is a lower bound for the absolute diagonal divided by \(n^2\). Taking \(M_0\) to be an upper bound for the sum of absolute values of the last eight retained coefficients, induction gives \(|a_{N+j}|\le M_0\rho^j\) for \(j>0\). Indeed the same inequality already holds for \(-7\le j\le0\). At \(t=1\) the absolute value and \(t\)-derivative errors are bounded by \(T=M_0\rho/(1-\rho)\) and \(T(N+|e|+1/(1-\rho))\). Both errors are added to the balls before passing the value and the derivative divided by \(h\) to the next step.

Use the determinant \(R_L R'_R-R_R R'_L\) at the common endpoint. Secant iterations from \((.84,.87)\) and \((1.48,1.52)\) propose rational intervals before consulting the printed frequency values. Recomputing both endpoints with 512-bit real Arb gives signs \((-,+)\) and \((+,-)\), respectively, with absolute values greater than \(10^{-21}\). The exact determinant is continuous by the nonresonant Frobenius expansion and ordinary evolution in the open exterior. Each sign change proves existence of a zero, hence proportional nontrivial horizon solutions by uniqueness at the matching point. No assertion about multiplicity, uniqueness within a bracket or dominance follows from the sign test.

## Offline reproduction

From the repository root with python-flint 0.9.0 installed, run

~~~sh
export OPENBLAS_NUM_THREADS=1
python3 -B independent/scalar.py | diff -u independent/scalar.json -
~~~

The script uses no saved numerical inputs. Its JSON reports decimal endpoints, determinant signs, normalization and the absolute comparison threshold \(5\cdot10^{-11}\).

# The optical kernel on the full product

## 1. Theorem K. Global infinitesimal rigidity and normalization

Let a smooth real first variation of the metric and two-form solve linearized source-free Einstein–Maxwell, at fixed \(3h=\Lambda\), on the regular product \([0,\infty)\times[r_+-\epsilon^\prime,r_c+\epsilon^\prime]\times S^2\) of the stationary family section, with \(\epsilon^\prime=L\delta\epsilon>0\). Here \(a>0\) and \(Q^2+P_{\mathrm{mag}}^2\ne0\). Suppose **both Maxwell null directions have zero first variations of their transverse acceleration and shear**. Then the variation is a sum of the four physical parameter derivatives and a single smooth simultaneous Lie derivative. No time, azimuthal or horizon invariance of the variation is assumed. The complex statement follows by complexification after imposing both chiralities. These are precisely optical hypotheses available at the end of the radiation and projection arguments above. This lemma does not claim that just two extreme Weyl entries suffice.

Every varied quantity in this proof lives over \(\mathbb R[\epsilon]/(\epsilon^2)\), with a commuting \(i\) where needed. Thus a field equation asserts exactly its background and linearized equations. A quotient, root choice, orthonormalization or coordinate change is used only with invertible background denominator, root derivative, metric block or Jacobian, respectively. On overlapping open sets the first-order pullback of a tensor by \({\rm id}+\epsilon Y\) is just its Lie derivative added to its first variation. Nothing requires a flow defined for a common nonzero deformation parameter.

Use \(p=a\cos\theta\) here for latitude and \(S=r^2+p^2\). On an ordinary rectangle (\(\Delta\ne0,\ |p|<a\)), initially on the orbit cover, set
\[
 \tau=t_{\rm BL}-a\phi_{\rm BL}/\Xi,\quad \psi=\phi_{\rm BL}/(a\Xi),\quad
 T_r=d\tau+p^2d\psi,\quad Z_p=d\tau-r^2d\psi.
\]
Write \(T=\partial_\tau,\ V=\partial_{\phi_{\rm BL}},\
 Z=\partial_\psi=a^2T+a\Xi V\), which extend in the regular chart. In this section \(D,P\) denote the two Carter functions. The background has
\[
 \begin{split}
 g_C&=S(dr^2/D+dp^2/P)+(-D T_r^2+P Z_p^2)/S,\\
 D&=\Delta,\quad P=(a^2-p^2)(1+hp^2),\quad
 E=dr\wedge T_r,\quad B=dp\wedge Z_p=*E,\\
 U&=E-iB,\quad \Phi=F-i*F=sU,\qquad
 s=q/(r-ip)^2,\quad q=\Xi(e+i m).
 \end{split}                                                     \tag{K1}
\]
The sign \(*E=B\) uses the orientation above, opposite to \(E\wedge B\). Indeed \(B=-d(\cos\theta)\wedge\lambda_2\). Both areas are regular at the corners. The radial changes of \(T_r,Z_p\) in the two area products drop out. At a pole use \(d(\cos\theta)\wedge d\phi\) combined as the smooth sphere area.

For the variation, the stress endomorphism \(2\mathcal T^\sharp\) has eigenplanes of signs \(-,+\) with eigenvalues \(\mp |s|^2\). One way to obtain them algebraically is to square the endomorphism. The result is \(( (F_{ab}F^{ab})^2+(F_{ab}(*F)^{ab})^2 )I/4\), by the two-form contractions, or by putting the background in its two blocks and differentiating. The distinct projectors are smooth. Since \(F^\sharp\) commutes with the stress, \(F\) is a real combination of the two continued area forms with the background orientations. Thus (K1) defines the varied \(s\) without a frame ambiguity. Equivalently \(s^2=(-F_{ab}F^{ab}+iF_{ab}(*F)^{ab})/2\). Define the varied scalar \(z\) by \(s z^2=q\), keeping this numerator fixed for now, with \(z_0=r-ip\). This only uses \(q\ne0\). The field \(\Phi\) is closed.

## Lemma K.2. A jet identity from optics and Maxwell

The argument here bypasses division by a Weyl–Ricci eigenvalue difference. In an adapted orthonormal frame take \(E=e^{01}, B=e^{23}\), \(\eta={\rm diag}(-1,1,1,1)\). Let
\[
 C_{aiA}=g(\nabla_{e_a}e_i,e_A),\quad i,j=0,1,\quad A=2,3.
\]
For \(e_0\pm e_1\) vanishing transverse accelerations say
\(C_{00A}+C_{11A}=C_{01A}+C_{10A}=0\).
The symmetric trace-free parts of \(C_{AiB}\) vanish, since they vanish on both sums and differences. These are eight real equations, allowing arbitrary twist and expansion. Internal plane connections do not enter \(\nabla E\). More explicitly,
\[
 (\nabla_a E)_{iA}=\sum_j E_{ij}\eta^{jj} C_{ajA},
 \qquad (\nabla_a E)_{01}=(\nabla_a E)_{23}=0,\quad
 L_a=\nabla_a E-i*\nabla_a E .
\]
Put \(f=dz/z\). Since \(d\Phi=0\) and \(*\Phi=i\Phi\), the divergence of \(\Phi\) vanishes. Using \(\Phi=sU\) and \(ds=-2sf\) gives \(w_b=\nabla^a U_{ab}=2 f^a U_{ab}\), hence
\[
 f=(-w_1,-w_0,iw_3,-iw_2)/2.
\]
For \(N_{abc}=L_{a,bc}+f_aU_{bc}\), \(j_c=\eta^{ab}N_{abc}/3=w_c/2\), substitution gives
\[
 2N_{abc}-N_{bca}-N_{cab}=3(\eta_{ab}j_c-\eta_{ac}j_b).           \tag{K2}
\]
Here is a short way to reproduce the entire substitution. Assign \(C_{00A},C_{01A},C_{2i2},C_{2i3}\) freely, assign \(C_{11A},C_{10A},C_{3i3},C_{3i2}\) respectively by the signs \(-,-,+,-\) on those entries. For each free column form the two \(iA\) rows of \(\nabla_a E\) as \(C_{a1A},C_{a0A}\). Take the star with volume component \(-1\), contract for \(w\), and use the displayed \(f\). The alternating remainder \(N_{abc}-\eta_{ab}j_c+\eta_{ac}j_b\) has zero repeats and equal cyclic entries. [The exact substitution](kernel/kernel.cpp) checks 48 real polynomial identities for the 24 slots \(a,b<c\) at once, with all eight variables independent. This is a linear identity on the permitted jets, including the infinitesimal part. It is also sensitive to loss of any of the four optical conditions.

Define
\[
 \mathcal H=H+iW=-z U,\quad
 \xi^b+iJ^b=\nabla_a\mathcal H^{ab}/3.
\]
At the background \(H=-rE+pB,\ W=pE+rB=-*H\). By (K2) each real part \(H_1=H,W\) with current \(X=\xi,J\) satisfies
\[
 \nabla_a(H_1)_{bc}=(dH_1)_{abc}/3+g_{ab}X_c-g_{ac}X_b .          \tag{K3}
\]
The currents are Killing. In fact \(\nabla_b X^b=0\) by antisymmetry, and applying \(\nabla_a\) to \(\nabla_b(H_1)^a{}_c\), commuting derivatives and symmetrizing gives
\[
 -2\nabla_{(b}X_{c)}
 =\mathrm{Ric}_{d(b}(H_1)^d{}_{c)}
   -R^d{}_{(c|a|b)}(H_1)^a{}_d=0 .
\]
We use \([\nabla_a,\nabla_b]v^c=R^c{}_{dab}v^d\). The Riemann term cancels by pair interchange against the skew form. Ricci is scalar on each plane by the field equation. The exterior term drops by antisymmetry. Direct divergence using density \(S\) gives \(\xi_0=T,\ J_0=0\).

### Lemma K.2a. Inheritance on the whole product

If \(X=X_0+\epsilon X_1\) is a global Killing field for this metric jet, then \(\mathcal L_X F=0\) over the dual numbers, and \(Xz=0\).

**Proof.** The infinitesimal identities here are identities for the *pair* of coefficients. In particular \(\mathcal L_{X_0}\dot g+\mathcal L_{X_1}g_0=0\). Naturality of Ricci (differentiate a local flow first, then take the first variation) implies \(\mathcal L_X\mathcal T^\sharp=0\). The projectors are polynomials in this endomorphism with scalar coefficients obtained from the positive square root of one quarter the trace of its square. These coefficients and hence the projectors are invariant. The normalized areas are invariant too. For instance their restrictions to their own rank-two bundles are top forms. The coefficient of their Lie derivative is zero by differentiating their constant squared norm. There is no mixed component by invariance of the projectors. All arguments commute with changes of local oriented frame. Thus
\[
 \mathcal L_X\Phi=c\Phi,\qquad c=X(s)/s.
\]
Here \(s\) is a unit everywhere. Closedness gives \(dc\wedge\Phi=0\). The map \(\alpha\mapsto\alpha\wedge\Phi\) is invertible pointwise. In a split frame the components along the first plane are multiplied by \(-is\) and wedged with the second area, while those along the second are multiplied by \(s\) and wedged with the first. Its inverse extends across the axes and both horizons since the planes are defined by a smooth nonvanishing spectral gap. Consequently \(dc=0\) coefficientwise on the connected product. For an embedded full sphere \(i\),
\[
 c\int i^*\Phi=\int d(i^*\iota_X\Phi)=0,\qquad
 \int i^*\Phi=4\pi(m-i e)+O(\epsilon).
\]
The period is a unit even when one real charge is zero. Cartan's identity used here requires no tangency of \(X\) to the sphere. Thus \(c=0\), and differentiation of \(s z^2=q\) gives \(Xz=0\). This proves the claim without requiring completeness of an isometry group. \(\square\)

### Lemma K.2b. No hidden background symmetries

The full global Killing algebra of the background on this product is the real span of \(T,V\).

**Proof.** Apply K.2a with constant metric and Maxwell jets. On an open box inside the ordinary exterior, the field has only orbit components because it kills both \(r,p\). The mixed equations are \(G_{AB}\partial_i X^B=0\) for base indices \(i\) and orbit indices \(A,B\). The Gram block is invertible. Therefore \(X^B\) depends only on orbit coordinates locally. At any fixed orbit point its derivative matrix \(A\) obeys \(GA+A^tG=0\) for every base point of that box. If \(A\ne0\), \(GA\) is nonzero skew of order two and hence invertible. All \(G\) then belong to the same one-dimensional subspace spanned by \(\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right) A^{-1}\). For fixed interior latitude, the polynomial \(SG\) in \(r\) has the same property by applying linear functionals annihilating that subspace. At the event root it is \(P Z_p^2\), nonzero of rank one. This is impossible. The field thus has constant orbit coefficients on the box. Subtract the corresponding global linear combination of \(T,V\). For a Killing field the derivative of its first jet is a linear function of that jet, by the differentiated Killing equation in K.7 with zero source. Uniqueness for a linear ODE along any piecewise smooth path forces the difference to vanish throughout the connected interior. Smoothness gives equality on the faces. In particular the purely infinitesimal current \(J\) equals \(\alpha T-bZ\) with real infinitesimal constants \(\alpha,b\). \(\square\)

## Lemma K.3. Removing the imaginary current globally

The conformal transformation of principal forms is familiar for exact accelerating metrics, for example [Kubizňák and Krtouš](https://arxiv.org/abs/0707.0409). We use it on the unknown variation. There is no assumption of a known accelerating tangent or of an axis-regular accelerating model.

First replace \(\mathcal H,z,q\) by \((1-i\alpha)\mathcal H,(1-i\alpha)z,(1-2i\alpha)q\). This keeps \(s=q/z^2\), leaves \(\xi\) unchanged, and gives \(J=-b Z\). Now put
\[
 f_0=rp,\quad L=1-b f_0,\qquad
 \widetilde g=L^2g,\quad \widetilde{\mathcal H}=L^3\mathcal H,\qquad
 \widetilde z=Lz .
\]
Here \(f_0\) only needs background values, which are smooth globally. The connection difference
\(\delta^a_b l_c+\delta^a_c l_b-g_{bc}l^a,\ l=d\log L\)
adds \(l\wedge\mathcal H\) and
\(g_{ab}l^d\mathcal H_{dc}-g_{ac}l^d\mathcal H_{db}\)
to the rescaled derivative \(L^{-3}\widetilde\nabla_a\widetilde{\mathcal H}_{bc}\). This preserves (K3), and
\[
 \widetilde\xi^j+i\widetilde J^j
 = L^{-1}\big(\xi^j+iJ^j+\mathcal H^{ij} l_i\big).
\]
In the background \(E^{r\cdot}=-(r^2 T+Z)/S,\ B^{p\cdot}=(p^2 T-Z)/S\). Thus
\[
 H^{ij}\partial_i f_0=f_0 T^j,\qquad W^{ij}\partial_i f_0=-Z^j .
\]
It follows that \(\widetilde\xi=\xi,\ \widetilde J=0\). In particular \(\xi\) is Killing also for \(\widetilde g\), as \(\xi_0 f_0=0\), and \(\mathcal L_\xi\widetilde H=0\). We have used the original field equations only for \(g,F\). The rescaled metric need not be electrovac. The two-form \(\Phi\) itself is unchanged, with \(\widetilde U=L^2 U\) and \(\Phi=q\widetilde U/\widetilde z^2\).

Since \(\widetilde W=-\widetilde *\widetilde H\), its zero divergence gives \(d\widetilde H=0\). The derivative of \(\widetilde W\) is totally antisymmetric by (K3). Thus \(K=(\widetilde W^\sharp)^2\) is symmetric and Killing for \(\widetilde g\), by the cyclic product rule. Equation (K3) gives \(\widetilde\nabla_\xi\widetilde H=0\) and hence \(\widetilde\nabla_\xi K=0\). Also \(\mathcal L_\xi K=0\). Consequently
\(\zeta=K\xi\) commutes with \(\xi\) and is Killing. Indeed in the symmetric derivative, the two derivatives of \(K\) contracted with \(\xi\) sum to \(-\widetilde\nabla_\xi K=0\). The other two terms sum to \(\mathcal L_\xi K-\widetilde\nabla_\xi K=0\) with indices lowered. Directly \(\zeta_0=Z\), so \(\zeta_0 f_0=0\) and \(\zeta\) is Killing for \(g\) too. Global inheritance now applies. All expressions, including the transport of \(b f_0\), are first-order identities.

## Lemma K.4. Straightening the two symmetries

Write \(\mathcal V=(\zeta-a^2\xi)/(a\Xi)=V+X\) with background coefficients, and \(\xi=T+Y_0\), where \(X,Y_0\) are infinitesimal. The circle average \(\bar X\) is a background Killing field by averaging \(\mathcal L_V\dot g+\mathcal L_Xg_0=0\), hence a constant orbit combination. Set
\[
 Y_1=-\frac1{2\pi}\int_0^{2\pi}(s-\pi)(\exp s V)^* X\,ds .
\]
The pullback here is the vector-field pullback under the globally defined background rotation, including its action on tangent indices. Since its derivative in \(s\) is the pullback of \([V,X]\), integration by parts gives \([V,Y_1]=-X+\bar X\). The coefficient of \(\epsilon\) in the equation for \(\mathcal V\) reads
\[
  \mathcal L_V(\dot g,\dot F)=-\mathcal L_X(g_0,F_0).
\]
Averaging is intrinsic and smooth even at the fixed points. Subtracting the simultaneous Lie derivative by \(Y_1\) changes the variation of a background vector \(A\) by \(-[Y_1,A]\). Thus it leaves the correction of \(\mathcal V\) equal to \(\bar X\), which by K.2b has constant orbit coefficients. This proves axisymmetry of the transformed pair since \(\bar X\) preserves both background tensors. Commutation of \(\xi,\mathcal V\) gives \([V,Y_0+[T,Y_1]]=[T,\bar X]=0\). Denote the corrected time coefficient by \(Y'\). In regular time and angle, \(T\) has the constant components \(L_0^{-1}\partial_t-\omega V\). With the natural product identification of tangent spaces along the time factor set
\[
 Y_2(t,x)=-L_0\int_0^t Y'(s,x)\,ds.
\]
The integral commutes with rotations, so \([T,Y_2]=-Y'\), \([V,Y_2]=0\). It is smooth on every compact subslab up to all faces, including the two horizon spheres. Subtracting this Lie derivative puts \(\xi=T\) exactly to first order while \(\mathcal V=V+\bar X\) is unchanged. The pair is now stationary as well. A change of argument of an infinitesimal constant times \(rp\) contributes only in second order, so the conformal construction is equivariant under each subtraction. Axisymmetry and stationarity apply also to the new scalars. The argument permits secular growth in both gauge fields.

### Lemma K.4a. Orthogonal transitivity without an orbit-space hypothesis

On ordinary rectangles the Ricci endomorphism of \(g\) preserves the orbit plane. Indeed \(K\) has eigenvalues \(\widetilde p^2,-\widetilde r^2\), where \(\widetilde z=\widetilde r-i\widetilde p\), and the plane is spanned by \(\xi,K\xi\). It therefore splits into its projections in the two stress planes since the eigenvalue gap is a unit. For either commuting Killing field \(A=T,V\), set \((\omega_A)_i=\epsilon_{ibcd}A^b\nabla^c A^d\). Differentiation gives \((d\omega_A)_{ij}=-2\epsilon_{ijab}A^a{\rm Ric}^b{}_c A^c\). The quadratic derivative terms cancel in antisymmetrization because the product of a skew two-form and its dual is scalar, and the second derivatives reduce to curvature by the differentiated Killing equation and first Bianchi. The [second-pass calculation](kernel/pressure.hpp) tests this contraction on a general algebraic curvature tensor and arbitrary skew first derivative. Contract with the other field. The result is zero by the orbit-plane property. Cartan's formula and commutation make each twist scalar constant. Both vanish at a cap by smoothness and \(V=0\). This is the Frobenius test for the orbit orthogonal spaces, identical for both conformal metrics.

For detail, the scalar \(\omega_A(B)\) with \(B\) the other generator has differential \(\mathcal L_B\omega_A-\iota_B d\omega_A=0\). For \(A=V\) the twist itself vanishes at a fixed point, and for \(A=T\) the contraction does. Both scalars extend by smoothness in the regular chart, so the same argument works on *each* radial component. Their vanishing says exactly \(T^\flat\wedge V^\flat\wedge dA^\flat=0\). The orbit Gram matrix is a unit on the ordinary rectangles. The annihilator of the two one-forms is therefore complementary to the orbit directions. The displayed wedge conditions say that both derivatives vanish on pairs of horizontal vectors. This is equivalent to closure of horizontal fields under brackets, by the formula for exterior differentiation.

On the orbit cover in background BL coordinates \(y^A\) and base coordinates \(x^i=(r,p)\), write the metric as
\[
 h_{ij} dx^i dx^j+G_{AB}(dy^A+\mathcal A_i^A dx^i)(dy^B+\mathcal A_j^B dx^j),
 \qquad \mathcal A_i^A=G^{AB}g_{Bi}.
\]
All entries are orbit invariant. At fixed base point the regular forward-time condition restricts the translated Boyer–Lindquist orbit to a connected time half-line times the lifted angle line. Invariance makes the coefficients single-valued functions of the base even on this restriction. The bracket of the horizontal lifts \(\partial_i-\mathcal A_i^A\partial_A\) is vertical with coefficients \(-(d\mathcal A^A)_{ij}\), hence zero. On a base rectangle choose an interior point \(x_*\). Each primitive is given by the straight-segment integral of \(\mathcal A^A\) from \(x_*\) to \(x\), since differentiating this integral and using closedness gives \(\mathcal A_i^A\). Adding it to \(y^A\) removes the mixed block over the *entire* rectangle. Possible divergences at the edges are dealt with separately in K.7. Since \(\xi,\zeta\) have constant orbit coefficients with invertible background matrix, they become the two coordinate vector fields by a single linear transformation on the orbit cover. The translations by these primitives have trivial monodromy. Only the linear transformation can affect the old angular deck translation. The proof uses derivatives of coordinates, so a restriction to nonnegative regular times merely restricts this calculation to its open domain. \(\square\)

## Lemma K.5. The Carter equations on independent first variations

Suppress tildes on the moving \(r,p\) in \(\widetilde z=r-ip\). The coordinates have invertible background Jacobian on the base, and the signed definition works through \(p=0\). There is no diagonalization across a repeated zero eigenvalue. Write \(\widetilde H=-r\widetilde E+p\widetilde B\). The derivatives of either unit area have zero projection on both areas by normalization and duality. In the adapted coframe projection of (K3) onto \(01,23\), with \(\xi=(v^0,v^1,v^2,v^3)\), gives
\[
 dr=(v^1,-v^0,0,0),\qquad dp=(0,0,v^3,-v^2).
\]
In particular the gradients are orthogonal. With plane projections \(\xi_r,\xi_p\),
\[
 \xi=\xi_r+\xi_p,\quad\zeta=p^2\xi_r-r^2\xi_p,\qquad
 D=S|dr|^2_{\widetilde g}=-S|\xi_r|^2,\quad
 P=S|dp|^2_{\widetilde g}=S|\xi_p|^2 .
\]
This determines the orbit metric by evaluating on \(u\xi+v\zeta\). The base metric is diagonal. Therefore \(\widetilde g=g_C\) of (K1), initially with two-variable functions. The continued areas are exactly \(dr\wedge T_r,dp\wedge Z_p\) by the unit norms, the indicated projections and the background signs. This applies also at negative \(D\) on the extensions.

The \(rrp,ppr\) equations of \(\widetilde\nabla_{(i}K_{jk)}=0\) read
\[
 2p\,\widetilde g_{rr}-S\partial_p\widetilde g_{rr}=0,\qquad
 -2r\,\widetilde g_{pp}+S\partial_r\widetilde g_{pp}=0 .
\]
For example \(K_{rr}=p^2\widetilde g_{rr}\), \(K_{pp}=-r^2\widetilde g_{pp}\), so the two mixed Christoffel terms in \(2\nabla_r K_{rp}\) give \(-S\partial_p\widetilde g_{rr}\). These identities give \(\partial_pD=\partial_rP=0\) **including the first variations**. For a varying \(g_{rr}=u\) the jet in the first equation is \(2\dot p u+2p\dot u-\dot S\partial_pu-S\,\delta(\partial_pu)=0\), where the derivative slot varies with the coordinates. In the moving chart \(\dot p=0\) and this is ordinary differentiation holding the chart arguments fixed.

We now recover the polynomials from the original field equation. The actual metric is \((1+2brp)g_C\), and \(\Phi=q(E-iB)/(r-ip)^2\) in these coordinates. Define \(q_2=q\bar q\). With indices raised by \(g_C\) let
\[
 A=(rD'-pP'-D+P)/S^2,\qquad R_r=-D''/(2S)+A,\quad R_p=-P''/(2S)-A .
\]
These are the two Ricci eigenvalues of \(g_C\). The Hessian of \(f_0=rp\) has plane eigenvalues
\[
 H_r=pD'/(2S)+rp(P-D)/S^2,\qquad
 H_p=rP'/(2S)+rp(D-P)/S^2 .
\]
For a reproducible derivation, insert (K1) and the inverse with orbit block
\((-(r^2 T+Z)^2/D+(p^2 T-Z)^2/P)/S\) in the Christoffel formula. Differentiate using
\(\partial_r+D'\partial_D+D''\partial_{D'}\) and
\(\partial_p+P'\partial_P+P''\partial_{P'}\) on the first jets. The contractions
\(\partial_k\Gamma^k_{ij}-\partial_j\Gamma^k_{ik}+
\Gamma^k_{kl}\Gamma^l_{ij}-\Gamma^k_{jl}\Gamma^l_{ik}\)
and \(\partial_{ij} f_0-\Gamma^k_{ij}\partial_k f_0\)
equal the sums of the two indicated eigenvalues times their respective metric blocks. The [FLINT calculation](kernel/kernel.cpp) performs these 32 rational identities with independent \(D,P,D',P',D'',P''\), before imposing any field equation.

Let \(t_r=-q_2/S^2,\ t_p=q_2/S^2\). The conformal connection difference in §3 gives the Ricci correction \(-b(2\nabla^2 f_0+(\Box f_0)g_C)\) for the actual metric. The covariant Maxwell stress scales by \(1-2bf_0\), since the two-form is fixed by this conformal change. Thus, for \(i=r,p\),
\[
 R_i=3h+t_i+b\{2H_i+2(H_r+H_p)+6h f_0-2f_0t_i\}.                 \tag{K4}
\]
All terms multiplying \(b\) are background terms. Substituting \(D_0=k+q_2-2Mr+u r^2-hr^4,\ P_0=k-u p^2-hp^4\) in the braces gives exactly \(R_i(0,2Mp^3)\), where the notation means the displayed linear differential expressions, without taking a metric inverse at zero. In fact the two answers are \(-4Mp^3/S^2\) and \(-6Mp/S+4Mp^3/S^2\). The \(q_2\) terms here cancel only with the Maxwell correction included. Subtract \(2bMp^3\) from \(P\). The trace now gives \(D''+(P-2bMp^3)''=-12hS\). Separation and two integrations introduce one quadratic, two linear and two constant coefficients. The radial equation sets the radial constant minus the angular constant to \(q_2\). Hence
\[
 D=k+q_2-2Mr+u r^2-hr^4,\qquad
 P=k+2np-u p^2+2bMp^3-hp^4 .                                    \tag{K5}
\]
Here \(n,b\) are purely infinitesimal. This derivation uses no uniqueness theorem for a family of exact Carter metrics.

One final constant dilation \((r,p,\tau,\psi)\mapsto(d r,d p,\tau/d,\psi/d^3)\), \(d_0=1\), takes \(D(r)\) to \(d^4D(r/d)\) in the new argument, and similarly for \(P\). The areas in (K1) are unchanged, \(q\mapsto d^2 q\), \(M\mapsto d^3M\), \(k\mapsto d^4 k,\ u\mapsto d^2u\). Set \(u+hk=1\) by solving the linear equation with derivative \(2(1+ha^2)\). Write \(k=a^2\) with the positive branch. These choices may initially depend on the ordinary radial component.

## Lemma K.6. Two full caps

The varied \(r,p\) extend as smooth invariant scalars up to both caps. They were obtained from the smooth Maxwell scalar by a constant phase, a smooth conformal change and the last constant dilation. The physical circle generator is a constant combination \(V=A_V\partial_\tau+B_V\partial_\psi\) in the final coordinates, with background \(B_V=1/(a\Xi)>0\). The orbit generators are smooth global fields on this component. At a fixed point \(g(V,\partial_\tau)=g(V,\partial_\psi)=0\). Evaluating the orbit block in (K1) at the moving pole values (using the nonsingular two by two matrix of \(T_r,Z_p\) on the orbit indices) gives
\[
 A_V+B_Vp_\pm^2=0,\qquad P(p_\pm)=0 .
\]
Here \(D\) is a unit and \(A_V-B_V r^2\) has nonzero background. The same \(A_V,B_V\) must work at both poles because the orbit change was constant on the connected rectangle. For the varied positive \(a\),
\[
 p_\pm=\pm a+(n+bMa^2)/\Xi .
\]
Both roots have the same shift, by the slopes \(\mp 2a\Xi\) of the even part. Equality of squares yields \(n+bMa^2=0\).

For the second test, the generator in a polar disk is \(x\partial_y-y\partial_x\). Invariance at its center makes the positive metric block there scalar and orthogonal to the fixed surface. Expanding \(l=g(V,V)\) gives the limit \(|dl|_g^2/(4l)=1\) including the variation. Indeed \(l=c(x^2+y^2)+O((x^2+y^2)^2)\) with \(c\) a unit. In Carter coordinates
\[
 l=(1+2brp)\{P(A_V-B_Vr^2)^2-D(A_V+B_Vp^2)^2\}/S .
\]
At either root its leading term is \((1+2brp)B_V^2 S P\). The radial derivative vanishes to first order in the distance from that root, while the angular inverse metric contributes \((1-2brp)P/S\). The limit is \((B_VP'(p_\pm)/2)^2\). These divisions are valid for the jet of the limit since \(p-p_\pm\) has a factor \(x^2+y^2\) with nonzero smooth leading coefficient by invariance and its background value. After the first test has set the root shift to zero, the signed slopes have opposite signs. Their sum then gives \(n+3bMa^2=0\). Now \(2Ma^2\) is a unit. Thus
\[
 b=n=0,\qquad B_V=1/(a\Xi),\qquad A_V=-a/\Xi .                    \tag{K6}
\]
The two tests use different data. Equality of the circle directions alone would allow an acceleration with compensating NUT.

Convert back to the physical BL coordinates of the varied member (\(t_{\rm BL}=\tau+a^2\psi,\ \phi_{\rm BL}=a\Xi\psi\)). Equation (K6) means their derivatives along the old \(V\) are exactly \(0,1\). Thus the first variation of the coordinate change has no multiple of the multivalued angle in **either** component. The earlier base translations are single-valued, and the time coordinate is nonperiodic. The expressions for \(g,\Phi\) are now precisely the physical member with numerator \(q\), in both principal areas. Pulling back, on each punctured ordinary component we have the simultaneous family and Lie representation with an axisymmetric generator. Conversion to the regular family identification of the stationary family is at this step only on the ordinary component, where each logarithmic chart change is smooth. This does not assume a BL chart variation extends to a horizon.

## Lemma K.7. Extension and matching

First extend this representation to each full sphere away from the horizons. The following argument also works at the final corners. If \(\mathcal L_Yg=k_1\) on a punctured disk times a parameter patch, put \(B_{ij}=\nabla_iY_j\). Differentiating \(\nabla_iY_j+\nabla_jY_i=(k_1)_{ij}\), adding the two cyclic derivatives and subtracting the third gives
\[
 2\nabla_i B_{jk}
 =\nabla_i(k_1)_{jk}+\nabla_j(k_1)_{ik}-\nabla_k(k_1)_{ij}
 +[\nabla_i,\nabla_j]Y_k-[\nabla_i,\nabla_k]Y_j-[\nabla_j,\nabla_k]Y_i .
\]
The commutators are curvature acting on \(Y\). In smooth Cartesian disk coordinates \(x_1,x_2\) and the remaining product coordinates \(z'\) this is a system
\[
  \partial_j Z=A_j Z+f_j,\qquad Z=(Y,B),
\]
with smooth matrix and vector entries through the center. Work first on the punctured disk over a relatively compact parameter patch. On one fixed positive-radius circle \(Z\) is bounded by smoothness and compactness. Integration on each inward radius gives a common bound by Grönwall since the segment lengths and coefficients are bounded. Substitution then gives uniform bounds for **all** first derivatives, including the parameter derivatives. Each radial limit exists by the resulting Lipschitz bound in radius. The difference on two such radii at radius \(\rho\) is bounded by the angular arc length times the gradient bound, at most \(C\pi\rho\). Thus the limit is independent of angle. The convergence is uniform locally in \(z'\) by the same estimates, so extension by the limit is continuous. Each \(A_jZ+f_j\) is now continuous as well. Along a coordinate segment meeting the center at one point the fundamental theorem of calculus follows by splitting the segment there and taking the two limits. For segments contained in the center surface use the same theorem on parallel segments with nonzero fixed disk coordinate and pass to the limit uniformly. Thus all first partial derivatives exist and equal the continuous right sides. The system gives smoothness by induction. At a face use the same segment argument from one side. This proof includes a horizon meeting an axis, since the connection and the inhomogeneous tensor are smooth in a regular product chart. Both field identities extend by continuity.

### Lemma K.7a. Identification of the four constants

Let the representations constructed above have constants \(c_j\) on the three ordinary radial components. The two forms \(\dot F,\delta(*F)\) are smooth and closed on the full product by the linearized Maxwell equations. Spheres at fixed time and different radii are homologous by a product cylinder, with no internal boundary at a horizon. On each component we just extended the Lie field over the sphere, so the Lie part has zero periods by Cartan's identity. Hence the last two components of all \(c_j\) agree. Use these *global* two numbers in the variation of the scalar defect (7) of Lemma P.3. That lemma is a computation on family directions and Lie derivatives, independent of global rigidity. The variation and its regular radial derivative extend smoothly. On each component their column is \(J_{a,M}(R)(c_{j,a},c_{j,M})^t\), with the second row in the normalization of (8). Evaluating the two one-sided limits at one equatorial point of a horizon yields equality of the two constant vectors since \(-4a(1-ha^2+2hr^2)/\Xi^{9/2}\ne0\). Here \(h=\Lambda/3\) and the derivative is taken with the **background** coordinate \(r\) in the regular chart. Repeat at the other horizon. This identifies a single \(c\). Subtraction of the corresponding family derivative is now a smooth operation on the entire product. \(\square\)

### Lemma K.7b. A global primitive for the orbit coefficients

Continue with the representative after subtracting the two globally smooth straightening fields of K.4, and then the common family variation of K.7a. The original variation need not be axisymmetric. To glue the remaining gauge off the poles, take the variation of \(z=(q/s)^{1/2}\) with fixed original numerator for this remainder. Its real part and negative imaginary part give \(Yr,Yp\) on every component. Use these smooth functions for a base vector in regular \((t,r,p,\phi)\) coordinates across the horizons. Subtract it, and write the remaining generator locally as \(yT+vV\) with \(V y=Vv=0\). Its metric image is
\[
 T^\flat\otimes\alpha+\alpha\otimes T^\flat+
 V^\flat\otimes\beta+\beta\otimes V^\flat,\quad
 \alpha=dy,\quad\beta=dv,\quad \alpha(V)=\beta(V)=0 .
\]
This linear map on the constrained fibers is injective everywhere off the axes. Indeed the full unconstrained kernel consists of \((cV^\flat,-cT^\flat)\) by independence of the two covectors even at a horizon. Also
\[
 g(V,V)=\frac{(1-\cos^2\theta)\{(1+ha^2\cos^2\theta)(r^2+a^2)^2
                  -a^2(1-\cos^2\theta)\Delta\}}{\Xi^2 S}>0
\]
off the caps, including the collars. Indeed \(A^2-a^2|\Delta|>0\) there in event units by the interval bound in the kernel certificate. More explicitly take \(\tau_1=T^\flat,\tau_2=V^\flat\), and complete to a coframe. The coefficients with one index in the complement show that both unknown one-forms lie in the span of \(\tau_1,\tau_2\) when their tensor image is zero. Comparing the remaining two diagonal entries and then the off-diagonal entry gives the asserted one-dimensional unconstrained kernel. Evaluating its first one-form on \(V\) kills its scalar. This proof avoids inverting the Gram matrix of the orbits at a horizon.

Use auxiliary positive bundle metrics and write the constrained map as \(L\). The pointwise operator \((L^*L)^{-1}L^*\) is smooth by injectivity. Apply it to the smooth metric remainder after subtraction of the base Lie derivative. On the dense ordinary set it gives the original \(dy,dv\), so the output pair is closed everywhere off the axes and satisfies the tensor equation there. The punctured product retracts onto an angular circle, generated by \(V\), and both forms annihilate that field. Their integrals over every closed curve vanish by the homotopy formula. Integrate each from a common base point using any piecewise smooth path. Path independence gives global functions, smooth by using short straight segments locally and smooth to the faces by the same formula. On each ordinary component the new primitives differ from the original orbit coefficients by constants. The corresponding change in the generator is a constant combination of \(T,V\), which by K.2a preserves the Maxwell tensor as well as the metric. Both Lie identities therefore hold on the entire punctured product by continuity.

Finally the disk argument of K.7 applies to this *single* generator with the now globally smooth metric remainder as source. Local extensions agree by density, including at the four intersections of horizons and axes. Adding the two smooth fields subtracted in K.4 finishes the proof of Theorem K. If two such representations exist then Lemma P.3 gives equality of the parameters and K.2b describes all possible differences of the two generators. \(\square\)

# The nondecaying Laurent space of the charged wave system

## P.1. Statement and inputs

Fix \(\Lambda=3H>0\), physical parameters \(p=(M,a,e,m)\), \(\Xi=1+Ha^2\), and
\[
  (r_-/r_+,r_c/r_+,a/r_+)\in[.21,.22]\times[1.01,1.03]\times[.20,.21].
\]
The two numerators are \(N=\Xi(e,m)\). Keep the entire charge circle. Use (2)–(3) of the stationary family with its regular stationary time \(t\), extended slice \(X=[-\epsilon,1+\epsilon]\times S^2,\ 0<\epsilon\le .01\), and orientation \(dT\wedge dr\wedge\Omega\). Thus \(F=m\Omega+dA_p\), with a single global reduced one-form. All parameter derivatives hold the cosmological constant, reference time unit and abstract product coordinates fixed. In particular
\[
 \dot N=\Xi(\dot e,\dot m)+2Ha\dot a(e,m).                            \tag{1}
\]
Put \(\mathcal B=(g,F)\). For arbitrary \(\pi\in\mathbb C^4\) write \(b(\pi)=D_p\mathcal B\,\pi\). For \(c=(c_M,c_a,c_e)\) write \(v(c)=D_p(g,A_p)(c,0)\), including the derivative of both numerators in (1). The fields are smooth through both horizons and caps by the factorizations in the stationary family chapter §2. For instance the angular coefficient of \(A_p\) is \((1-z^2)(N_e r a-N_m z a^2)/(\Xi(r^2+a^2z^2))\) for \(z=\cos\theta\).

Use \(\mathcal G(Y,\varphi)=(\mathcal L_Yg,\iota_YF+d\varphi)\) and \(\Pi(k,A)=(k,dA)\). **Theorem P.** With the preceding estimates we obtain
\[
 \begin{split}
 Pu=0,\quad(\partial_t+i\sigma)^k u=0,\quad k\ge1,\quad
        \Im\sigma\ge0
 &\ \Longrightarrow\quad
 Cu=0,\quad u=v(c)+\mathcal G\xi,\\
 &c\ \text{unique},\quad \sigma\ne0\ \Longrightarrow\ c=0 .
 \end{split}                                                       \tag{2}
\]
The domain is that of smooth Laurent states, or the high-order extendible graph realization described below. The lift is smooth and single-valued. It has annihilating order at most \(k\) at nonzero frequency and \(k+1\) at zero, modulo stationary symmetries. All three physical coordinates occur in the stationary quotient, including in the quotient of the generalized zero pole of \(P\). The magnetic class gives the fourth in field strengths. We also obtain the full cut-column matrix (12)–(14) on arbitrary wave data.

We use the forward expansion proved in the contour chapter for the full wave pencil and the subsidiary estimate in the damping chapter for all smooth polynomial states. The radiation and kernel chapters are used on solutions of the ungauged equations. In particular no restriction on the data exciting the Laurent coefficients is imposed. The adjoints below act on distributions supported on the closed extended slice. All spatial pairings include the exits.

## Lemma P.2. From the fourteen entries to a field-strength representation

Use the signs of the stationary family chapter. Let \(G k=k-\tfrac12g\,{\rm tr}_g k,\ J_b=\nabla^a F_{ab}\), \(\mathcal R={\rm Ric}-\Lambda g-2\mathcal T\), with \(\mathcal T_{ab}=F_{ac}F_b{}^c-g_{ab}F_{cd}F^{cd}/4\). Then
\[
 \begin{aligned}
 E&=(2\mathcal R',-J')\Pi,\quad C(k,A)=({\rm div}\,G k,{\rm div}\, A),\\
 D(c,l)&=(-2\nabla_{(a}c_{b)}+2\lambda G(V_d^\flat\odot c-e_d g\,c(V_d)),
                     -dl+\mu V_d^\flat l),\qquad P=E+DC,\\
 B(U,V')&=({\rm div}\,G U-4F_b{}^cV'_c,{\rm div}\,V'),\qquad L=C\mathcal G .
 \end{aligned}                                                       \tag{3}
\]
Here \(V_d,\lambda,\mu,e_d\) are the choices in Theorem D, and symmetrization has weight \(1/2\). The covariant current uses the varied connection and inverse. In particular for \(f=dA,\ \gamma=\Gamma'[k]\),
\[
 J'_b=\nabla^a f_{ab}-k^{ac}\nabla_c F_{ab}
   -g^{ac}\big(\gamma^d_{ca} F_{db}+\gamma^d_{cb}F_{ad}\big).
\]
On a closed field \({\rm div}\,\mathcal T=F_b{}^c J_c\) by the cyclic identity and \({\rm div}\,J=0\) by antisymmetry of the raised density. Differentiate the resulting contracted Bianchi identities at the solution. Covariance and Cartan's identity give the other half of the complex,
\[
 BE=0,\quad BP=BD C,\quad E\mathcal G=0,\quad P\mathcal G=DL,\quad Ev(c)=0.
                                                                    \tag{4}
\]
In particular (4) applies even to time-dependent gauges on a magnetic background, with no background potential chosen for the Lie action.

For clarity the graph realization at order \(s\) has spatial domain \(\{w\in\bar H^s:\widehat P(0)w\in\bar H^{s-1}\}\) with target \(\bar H^{s-1}\). The change with frequency in the stationary operator has order at most one. There is no extra boundary datum hidden in (2). For any two sufficiently high spatial orders, the resolvents coincide on smooth inputs on their common connected meromorphic region by uniqueness high up and continuation. Hence every negative Laurent coefficient on smooth inputs is in all these orders. The range on smooth inputs is the whole finite-dimensional range by density. This applies to every order of a principal part, including after testing with holomorphic jets. Sobolev embedding on the extended slice yields smoothness also at the corners. For a finite-order graph solution \(u=e^{-i\sigma t}\sum_{j<k}t^j u_j\), its zero-past transform on \(\Im\zeta>\Im\sigma\) is
\[
 U(\zeta)=\sum_{j<k}i^{j+1}j!\,u_j/(\zeta-\sigma)^{j+1}.
\]
Multiplying by the pencil gives the entire jump polynomial of §5 in the graph target \(\bar H^{s-1}\), since \(Pu=0\) for positive time. Hence the principal coefficients of \(U=\widehat P^{-1}(\widehat P U)\) are smooth by the preceding argument. This avoids applying an equal-order forward estimate to an order-one commutator.

Apply \(B\) to \(Pu=0\). The smooth field \(Cu\) satisfies \(BD(Cu)=0\), with the same frequency and no larger polynomial degree. The subsidiary estimate yields \(Cu=0\), hence \(Eu=0\), for **every** pole under consideration. No compatibility condition on the data that excited the pole is needed.

The geometric implication has three parts.

1. **RADIATION** derives the tangent duality rotation, moving tetrad, both exact curvature and optical systems, separation of the operator on angular columns, and corner weights. The charge rotation is at the field-strength level. Its stress planes, including their first variations, are unchanged. Complex fields require the reflected conjugate test as well.
2. **SPECTRAL** proves that no nonzero radiative polynomial survives these equations. In particular it proves the graph-domain and projection assertions, including the critical angular half-power, and excludes joint columns through the shifted smooth germ at either synchronous end. The continuation uses only a single expectation at an initial angular eigenvector. There is no global angular eigenvalue branch assumption. The same proof kills fields supported just in a collar. Taking the highest degree of the radiative output is essential, since higher metric coefficients can be invisible to it.
3. **KERNEL** proves the aligned reconstruction directly on the real infinitesimal solution, then complexifies. The optical rows for \(l\) and \(n\), with conjugates, give precisely the two real transverse geodesic conditions and two real shear conditions per line. This follows because the twofold contraction with the complex screen leg \((e_2+i e_3)/\sqrt2\) selects the screen diagonal difference and symmetric cross term, with no condition on twist. The unrotated planes are the same. Maxwell closure and these optical conditions suffice to build a conformal Killing–Yano form. Its currents preserve the whole Maxwell field by the nonzero global period. A conformal change kills the imaginary current before deriving the real Carter equations. Two independent cap tests and gauge continuation yield
\[
                 \Pi u=b(c_M,c_a,c_e,c_m)+\mathcal L_Y\mathcal B .     \tag{5}
\]
Here the matching in the last step uses only the independently proved readout in §3 below. No use is made there of (5) as a global hypothesis.

## Lemma P.3. Invariant rows

For a smooth pair \((k,f)\) with both linearized flux forms closed take their integrals on one oriented sphere,
\[
 \dot m=\frac1{4\pi}\int f,\qquad
 \dot e=\frac1{4\pi}\int *\left(f+\tfrac12{\rm tr}_g k\, F-k^\sharp\!\cdot F\right).
                                                                    \tag{6}
\]
Each index of \(F\) is acted on once in the last term. The background values are \(m,e\), by the stationary family chapter (3) and \(*E=B\) in (K1). The two variations are independent of radius and time by Stokes. In a simultaneous Lie variation the integrands are \(d\iota_YF,d\iota_Y(*F)\). This holds for arbitrary smooth \(Y\), with arbitrary normal component at a sphere. Exact changes of the one-form have zero field variation.

For real fields take the variation of the following expression using \(\mathfrak q=e+i m\), with (6) for the variations of the fluxes. Complexify the resulting real linear maps, keeping both real scalar rows. In particular there is no conjugation of the complex mode coefficient in this operation. Define
\[
 \mathcal S=(-F_{ab}F^{ab}+iF_{ab}(*F)^{ab})/2,\quad
 R-iP_0=(\mathfrak q^2/\mathcal S)^{1/4},\quad
 p_{a,M}(s)=\frac{1-Ha^2}{\Xi}s^2-\frac{2M}{\Xi^{3/2}}s+\frac{a^2}{\Xi^2}.
\]
On a member \(\mathcal S=(\Xi\mathfrak q/(r-ia\cos\theta)^2)^2\) by (K1), hence \(R-iP_0=(r-ia\cos\theta)/\sqrt\Xi\) on the continued branch. The phase cancels before taking the root. The nonzero charge and \(3a<r\) on the extended block give branch slack. Form
\[
 \mathcal I=(R^2+P_0^2)|dR|_g^2+H R^4-|\mathfrak q|^2-p_{a_0,M_0}(R).
                                                                    \tag{7}
\]
Only the last polynomial's **coefficients** are frozen. Indeed on a member the first three terms equal \(p_{a,M}(R)\), by \(g^{-1}(dr,dr)=\Delta/(r^2+a^2\cos^2\theta)\). Thus \(\mathcal I_0=0\) as a function. Its variation vanishes for every simultaneous gauge by naturality of the local tensors and (6). In coordinates \(\delta |dR|^2=-k^{ij}R_i R_j+2g^{ij}R_i\partial_j\dot R\). For \(k=\mathcal L_Y g,\dot R=Y R\) all derivatives of \(Y\) cancel, leaving \(Y|dR|^2\). Freezing the argument in the polynomial would spoil this cancellation in (7). The [jet tests](kernel/kernel.cpp) check both Hodge and gradient cancellations on the sixteen elementary gauge derivatives with arbitrary principal Maxwell coefficients.

Take \(\dot{\mathcal I},\ \sqrt\Xi\partial_r\dot{\mathcal I}\) along a regular radial line, using the background multiplier and coordinates in this derivative. On a family they equal the rows of
\[
 J_{a,M}=
 \begin{pmatrix}p_a&p_M\\\partial_s p_a&\partial_s p_M\end{pmatrix}_{s=R},
 \qquad
 \det J_{a,M}=-\frac{4a(1-Ha^2+2Hr^2)}{\Xi^{9/2}} .                \tag{8}
\]
These read out \((\dot a,\dot M)\) in that order. Indeed \(p_M=-2s/\Xi^{3/2}\) and \(p_a-s\partial_s p_a=2a(1-Ha^2)/\Xi^3+4Has^2/\Xi^2\). The determinant is separated from zero in event units by the [v5 ledger](kernel/kernel.json). This step works equally at a horizon. Consequently any local representations on adjacent ordinary components with the same fluxes and smooth common fields must have identical parameter coefficients. This supplies the matching in Lemma K.7.

Combining \(J_{a,M}^{-1}\), reordering and (6) gives a stationary readout \(\ell\) in order \((M,a,e,m)\) on solutions. It kills simultaneous gauges and gives the identity on the four family directions. For taking limits on arbitrary smooth remainders one can take the fluxes on a fixed interior sphere at the given time and extend them constantly in space before forming (7). This defines a stationary linear differential and trace rule on all variations, bounded in sufficiently high local Sobolev norms on joint spacetime slabs by trace and embedding, including the time derivatives in the scalar defect. The rule agrees with the intrinsic one on solutions. No decay or time degree restriction has been placed on \(Y\).

## Lemma P.4. Potential lift, polynomial orders and exact rank

In (5) the magnetic coordinate vanishes by exactness of \(dA\) and the Lie term. The one-form \(A-D_pA_p(c,0)-\iota_Y F\) is closed. The full product retracts onto \(S^2\), so its first cohomology vanishes and it has a smooth single-valued primitive \(\varphi\). This proves the claimed lift. The readout proves uniqueness of its three parameters. Since \(\ell(\Pi u)\) is a constant vector and commutes with the stationary derivative on solutions, \((i\sigma)^k(c,0)=0\). This includes a nonzero frequency whose BL frequency at some azimuth happens to vanish.

The kernel of \(\mathcal G\) consists of the orbit Killing vectors with compensators \(d\varphi=-\iota_YF\), and additive constants in \(\varphi\). This follows from Lemma K.2b at the background, and closedness and zero first cohomology. These generators are stationary since \(F(T,V)=0\), including in the shifted frame. Put \(D_\sigma=\partial_t+i\sigma\). In either case \(z_*=D_\sigma^k\xi\in\ker\mathcal G\). At nonzero frequency replace \(\xi\) by \(\xi-(i\sigma)^{-k}z_*\). At zero \(D_0^{k+1}\xi=0\). In particular an arbitrary polynomial gauge in the original presentation creates no higher physical coefficient.

Conversely \(v(c)\) gives stationary ungauged representatives with all three coordinates. To see the rank in the **actual wave pole space**, solve \(L\xi=-Cv(c)\) with zero Cauchy data. This ordinary triangular problem has diagonal entries \(\square+{\rm Ric}^\sharp\) on the lowered vector and \(\square\) on the function, and lower entry \({\rm div}\,\iota_YF\). On each finite slab it has a unique smooth solution by wave evolution with the two outflow faces. Then \(w=v(c)+\mathcal G\xi\) solves \(Pw=Cw=0\), with readout \((c,0)\) at every time. At the reference choose a pole-free line sufficiently close below zero to leave only nondecaying poles above. Apply the forward expansion to \(w\). The differentiated traces of the remainder tend to zero by Sobolev embedding on successive unit time slabs with the exponential weight. By (2) only its generalized zero-frequency part can have nonzero readout. Therefore, for \(\mathcal R\) the whole nondecaying Laurent space and \(\mathcal R_0\) its generalized zero space,
\[
  \mathcal R_0/(\mathcal R_0\cap{\rm ran}\mathcal G)
   \ \simeq\ \mathcal R/(\mathcal R\cap{\rm ran}\mathcal G)
   \ \simeq\ \mathbb C^3 .                                         \tag{9}
\]
Time translation acts trivially on these quotients. The proof does not assert semisimplicity, or that the uncorrected stationary \(v(c)\) itself obeys \(Cv(c)=0\). The ungauged field-strength statement gains \(b_m\), which has unit magnetic period. In particular, literal removal of all zero modes would be false.

## Lemma P.5. All adjoint jets and both Cauchy jumps

Choose a fixed stationary pairing on the spatial bundles, linear in the first entry. Write \(P=a_2\partial_t^2+a_1\partial_t+a_0\) with all spatial derivatives in the \(a_j\), including the mixed derivatives in \(a_1\). For wave data \(d=(f,u_0,u_1)\), zero-past extension gives
\[
 d_{\rm ext}=\mathbf1_{t\ge0}f+a_2u_0\delta'_0+(a_2u_1+a_1u_0)\delta_0,
 \qquad
 \lambda_d(\psi)=\int_0^\infty\langle f,\psi\rangle\,dt+
   \langle a_2u_1+a_1u_0,\psi(0)\rangle
       -\langle a_2u_0,\partial_t\psi(0)\rangle .                   \tag{10}
\]
Indeed differentiating the extended solution once adds \(u_0\delta_0\), twice adds \(u_0\delta'_0+u_1\delta_0\). No normal-versus-coordinate velocity conversion occurs here since \(u_1\) is the time-coordinate trace.

Here is an explicit construction of the raw dual matrix. Use the transform with \(e^{i\zeta t}\). For each pole \(\sigma\), let \(R_{-j}\), \(1\le j\le N\), denote the negative Laurent coefficients of \(\widehat P(\zeta)^{-1}\) in \(\zeta-\sigma\). Set \(F_d(\zeta)=\widehat d_{\rm ext}(\zeta)\) with jump \(a_2u_1+a_1u_0-i\zeta a_2u_0\). In the expression below \(v\) ranges over spatial tests of the solution coefficients. Use all \(1\le l\le N\),
\[
 \begin{split}
 b_{\sigma,l}(d)&=\sum_{j=0}^{N-l}R_{-l-j}\,F_d^{(j)}(\sigma)/j!,\\
 \psi_{\sigma,l,v}(t)&=e^{-i\bar\sigma t}
       \sum_{j=0}^{N-l}(-it)^j R_{-l-j}^*v/j!,\\
 \mathcal A(d)(t)&=-i\sum_{\sigma} e^{-i\sigma t}
      \sum_{l=1}^N \frac{(-it)^{l-1}}{(l-1)!}\,b_{\sigma,l}(d).
 \end{split}                                                       \tag{11}
\]
Here \(\mathcal A\) denotes the forward pole map, independent of the angular operator in SPECTRAL. The first line is the principal-part product. Its pairing with \(v\) is exactly \(\lambda_d(\psi_{\sigma,l,v})\), since differentiating the transform also differentiates the jump polynomial. The third line follows by moving the inverse line downwards, with the clockwise residue sign. These formulas can first be used on smooth compact-time data. The transform jets and the rows extend to the smooth weighted spaces on a strictly lower contour by exponential slack, using high enough spatial orders. Cutting a finite initial evolution gives the same formula for nonzero traces because the removed compact-time distribution has entire transform.

The raw tests in (11) span the adjoint Laurent space. In detail the resolvent of the adjoint pencil is the adjoint at the reflected frequency, with reversed domain duals. Taking arbitrary polynomial test jets under its residue gives exactly the second line, since multiplication by \((\zeta-\bar\sigma)^{l-1}\) selects that line. One may use the Banach adjoint on the dual of the stationary graph domain. Restricting smooth spatial tests already suffices since the combined ranges on the primal side are finite-dimensional and smooth, and smooth tests separate them. The residues solve the homogeneous adjoint equation by multiplication of the inverse identity. They have supported spatial dual convention, so all spatial integrations by parts below are adjoint identities on the extendible domain. This argument uses no assumed pairing of individual geometric eigenspaces.

Thus \(\ker\lambda=\ker\mathcal A\) by independence of exponential polynomials. Choose an independent raw basis \(\phi_i\) among (11). The vector of rows \((\lambda_d(\phi_i))_i\) is onto, even using only smooth forcing supported in the time interval \(1<t<2\), with arbitrary smooth spatial restriction up to the exits. Otherwise a nonzero combination would be zero there as a distribution, and pairing with spatial tests and using time analyticity would make it identically zero. This also explains why tests restricted to an open interior **spatial** subinterval have not been assumed sufficient.

## Lemma P.6. The matrix and its behavior under changes of gauge

Choose a basis \(r_j=v(c_j)+\mathcal G\xi_j\), \(1\le j\le d_*\), of \(\mathcal R\) with the first three \(c_j\) the coordinate vectors in \((M,a,e)\) and the others zero, using (9). One can first choose the basis by frequency. Since the operator is real, conjugation pairs \(\sigma\) with \(-\bar\sigma\). Real and imaginary parts on paired summands and the real subspace at fixed frequencies give the corresponding real basis. The physical unit lifts at zero can be averaged with their conjugates. With the fixed temporal cutoff \(\chi(t)\) equal to zero through time one and one from time two define the columns of the inverse chapter (10),
\[
 \begin{aligned}
 W_j&=\chi v(c_j)+\mathcal G(\chi\xi_j),\\
 \theta_j&=CW_j=[C,\chi]v(c_j)+[L,\chi]\xi_j,\\
 Z_j&=PW_j=E(\chi v(c_j))+D\theta_j,\qquad
 \mathcal A(Z_j,0,0)=r_j .
 \end{aligned}                                                       \tag{12}
\]
Indeed \(Cr_j=0\) and \(E\mathcal G(\chi\xi_j)=0\) on the ramp itself. The two traces are zero, \(\theta_j,Z_j\) are supported in \([1,2]\), and the unique forward solution equals \(r_j\) at late times. In particular \(\mathcal A\) is onto. Its kernel equality with the full row map and the preceding surjectivity show the number of independent raw tests is exactly \(d_*\).

Define the concomitant
\[
 {\cal J}(w,\psi)(t)=\langle a_2\partial_t w+a_1w,\psi\rangle
                       -\langle a_2 w,\partial_t\psi\rangle .
\]
Its derivative is \(\langle Pw,\psi\rangle-\langle w,P^*\psi\rangle\) by direct differentiation. Consequently the following is the **raw** matrix for the cut generators, expressed entirely in terms of Cauchy jets,
\[
 M_{ij}=\int_0^\infty\langle Z_j,\phi_i\rangle\,dt
       ={\cal J}(r_j,\phi_i)(0)
       =\lambda_{(0,r_j(0),\partial_t r_j(0))}(\phi_i).               \tag{13}
\]
Integrate first on \(W_j\) through the ramp, then use constancy on \(r_j\). If the two frequencies are distinct in the reflected pairing, constancy of an exponential times a polynomial gives zero. Within a shared frequency this formula keeps **all** constant and derivative entries of the jets, even when the ordinary eigenvector pairing degenerates.

The matrix is invertible since \(\mathcal A\) maps the columns to a basis and the two maps have equal kernels. With \(\psi_i=\sum_l\overline{(M^{-1})_{il}}\phi_l\), the full normalized matrix and coefficient formula are
\[
 \boxed{\quad \lambda_{(Z_j,0,0)}(\psi_i)
    ={\cal J}(r_j,\psi_i)(0)=\delta_{ij},\qquad
   \mathcal A(d)=\sum_j\lambda_d(\psi_j)r_j .\quad}                    \tag{14}
\]
For the last equality subtract the indicated linear combination of the columns from \(d\) and apply kernel equality. This is a matrix description independent of a numerical count of residual gauge poles. It also constructs a basis procedure from the resolvent, since the compact-time tests already span the image. One may collect independent images up to the total Laurent rank and reduce their physical rows by (8)–(9). For each resulting Lie equation, initial generator jets can be fixed modulo Killing jets by linear constraints at a base point and transport in Lemma K.7. A primitive with one fixed value completes the lift.

Several invariance distinctions matter.

* A different lift of the same \(r_j\), a different stationary primitive, or a different cutoff with the same two plateaus changes \(W_j\) by a compact-time term vanishing at the initial slice. Its image under \(P\) pairs to zero. A general simultaneous change of a family representative \(v(c_j)\mapsto v(c_j)+\mathcal G\eta_j\), with the corresponding generator subtraction, changes \(W_j\) by \(-[\mathcal G,\chi]\eta_j\) and has the same property. This last assertion needs no frequency restriction on \(\eta_j\).
* Changing the **late mode** by adding a pure gauge which itself solves the wave equation can change the gauge rows. The physical rows stay fixed by (6)–(8). For a basis change \(r'=rS\) preserving the indicated physical coordinates, \(S=\left(\begin{smallmatrix}I&0\\ B_*&D_*\end{smallmatrix}\right)\) with \(D_*\) invertible. Then \(M'=MS\) and the normalized coefficient array changes by \(S^{-1}\). An arbitrary Lie variation that fails \(C=0\) need not lie in the wave kernel. No invariance of all the gauge coordinates under such an operation is implied.
* More explicitly, let \(\lambda\) now denote the vector of normalized rows, with zero traces if omitted. For every smooth compact gauge source supported on the ramp, \(\lambda(D\theta)\) has its first three entries zero. The forward solution is \(\mathcal G\eta\) where \(L\eta=\theta\) with zero data, vanishing before the ramp. The invariant readout vanishes at every time. Its late pole part must therefore have zero physical coordinates by decay of the remainder. For the three bare family columns put \(B_0\) equal to the lower block of their normalized pairing. The full separate matrices, by (12)–(14), are
\[
 \lambda\big(E(\chi v)\big)=\binom{I_3}{B_0},\qquad
 \lambda\big(D[\theta_1,\ldots,\theta_{d_*}]\big)=
        \begin{pmatrix}0&0\\-B_0&I_{d_*-3}\end{pmatrix}.
\]
Thus independence of the separate gauge sources is unnecessary. The square splitting in the stationary family chapter has columns \((c_j,\mathbf e_j)\). Equations (10) and (14) work on arbitrary wave data, including incompatible ones. There is no auxiliary nongauge forcing column.
* With the stationary family chapter's external magnetic scalar the unreduced block is \(\left(\begin{smallmatrix}I&\lambda(Z^m)\\0&1\end{smallmatrix}\right)\), where the wave column \(Z^m\) is the variation of \((2\mathcal R,-J)\) on \((\chi g'_m,\Omega+d(\chi A'_m))\) with zero traces at the center. The scalar fixes this coefficient first. Subtract its wave image and the matrix becomes the identity, with reduced tests \(\lambda_d-y_m\lambda(Z^m)\) and \(y_m\). In the field-strength convention subtracting \(b_m\) before forming potential data gives the same direct scalar normalization. Periods of homogeneous constrained data are read with (6), including the metric term. There is no extra external electric row.

This proves (2), (9) and the cut-generator conclusion on the stated product, using the linear inputs of P.1. This argument supplies the center hypothesis of the nonlinear §1 via J.1. The proof concerns the center pole space. Continuity of the enclosing cluster, the rough inverse, and nonlinear convergence are separate issues.

## Lemma P.7. What remains of the full pole count

At a fixed center let \(\mathscr L_+\) consist of all finite sums of smooth generalized modes of \(L=C\mathcal G\) with nonnegative imaginary frequency. Its dimension is finite. Under Theorem P the **full** number of generalized wave degrees of freedom in that half-plane satisfies
\[
  d_* = 3+\dim\mathscr L_+-\dim\ker\mathcal G
      =\dim\mathscr L_+ .
\]
Here \(\ker\mathcal G\) acts on the pair of generators and has dimension three. This identity counts lengths of chains. It gives no numerical value for \(d_*\).

**Proof.** By (4), \(\mathcal G\mathscr L_+\) lies in \(\mathcal R\), and its kernel consists of the two compensated Killing fields and the constant scalar. Conversely a pure gauge state in \(\mathcal R\) has an exponential-polynomial lift by P.4. Since \(C\) annihilates this state the lift satisfies \(L\xi=0\). For a sum of modes use the splitting into frequencies, whose nonzero-frequency terms all have zero readout by P.4. Hence there is an exact sequence
\[
 0\to\mathbb C^3\to\mathscr L_+\xrightarrow{\mathcal G}\mathcal R
   \xrightarrow{\ell_{M,a,e}}\mathbb C^3\to0.
\]
This proves finiteness and the equality. The three-dimensional kernel occurs at frequency zero. The rank equality separately holds at every nonzero frequency by the same reasoning. \(\square\)

## Lemma P.8. Discreteness at a center and a quantitative criterion

Work in event units at graph order six. Take a large \(R\) so (H) applies on \(|\Re\zeta|\ge R\) in the band \(|\Im\zeta|\le 10^{-7}\), and enlarge it to put all the real poles strictly inside. Set \(A=\widehat P\) on this fixed graph, \(Y=\bar H^5\), and \(\mathcal X\) equal to the graph with its graph norm. Write \(S\) for the finite set of real poles. Around each \(s\in S\), choose a disjoint closed disk of radius \(r_s\le10^{-7}\) containing only that pole, by meromorphicity. Define
\[
 I=[-R,R]\setminus\bigcup_{s\in S}(s-r_s/2,s+r_s/2),\quad
 B=1+\sup_{u\in I}\|A(u)^{-1}\|_{Y\to\mathcal X},\quad
 C=1+\sup_{|\Re\zeta|\le R,\ |\Im\zeta|\le 10^{-7}}
                 \|A'(\zeta)\|_{\mathcal X\to Y}.
\]
All numbers are finite by compactness, including \(C\) since differentiation drops an operator order. Then
\[
 0<|\Im\zeta|\le\min\{10^{-7},(2BC)^{-1},\min_s r_s/2\}
 \quad\Longrightarrow\quad A(\zeta)\text{ invertible}.
\]
Omit the last minimum for empty \(S\). Indeed, inside the rectangle points projecting outside \(I\) are in the chosen disks. At the other points \(u=\Re\zeta\) the norm of \((A(\zeta)-A(u))A(u)^{-1}\) is at most \(1/2\), giving the inverse by a geometric series. Outside use (H). This proves strict separation at each center. Near a center use the persistent **contours** of C7, allowing poles inside a contour to move. A common empty punctured strip for all nearby *unprojected* pencils does not follow. Neither the finite radii nor the inverse bound on \(I\) have been evaluated by interval arithmetic.

# The tame inverse and the nonlinear implication

## 5. Center pairing and the normal operator

Fix a small pole-free depth \(\alpha>0\) from Lemmas F5, H4 and C1 with just the nondecaying cluster above the line at \(p_0\). Let \(E_p\) be the variation of \((2\mathcal R,-J)\) at the stationary pair acting on \((k,f)\) by \((k,df)\). Put
\[
 C_p(k,f)=(\operatorname{div}_{g_p}G_{g_p} k,\operatorname{div}_{g_p}f),\quad
 D_p=D_{g_p,p},\qquad P_p=E_p+D_p C_p .
\]
From (6)–(7) the stationary limit of the remainder differential is **exactly** \(P_p\), including its subprincipal and zeroth-order terms. Here the subscript \(p\) on \(D_p\) denotes evaluation. The term from differentiating the insertion against the gauge violation is zero at the stationary limit.

For \(\pi_m=0\), use \(v_p(\pi)=(g'_p\pi,A'_p\pi)\). Equation (3) gives \(E_p v_p=0\). To see directly that this choice of primitive is permissible in the center statement, any other primitive differs by a closed one-form, hence an exact form on this product. For stationary primitives the function may have a linear time term. Such changes are absorbed in the lifted generator before cutoff.

At the center take a real basis \(r_j\), \(1\le j\le k\), of the full generalized pole space in the real structure. By the center hypothesis it can be written
\[
 r_j=v_0(c_j)+\mathcal G_0\xi_j,\qquad
 \mathcal G_0(Y,\varphi)=(\mathcal L_Yg_0,\iota_YF_0+d\varphi),
 \quad C_0r_j=0 .
\]
Here \(v_0=v_{p_0}\). The first three \(c_j\) are the coordinate vectors in \((M,a,e)\) and all others are zero. Define
\[
 W_j=\chi v_0(c_j)+\mathcal G_0(\chi\xi_j),\qquad
 \theta_j=C_0W_j,\qquad Z_j=P_0W_j=E_0(\chi v_0(c_j))+D_0\theta_j.       \tag{10}
\]
This is a fixed finite list. The principal-part prescription of Lemmas C3–C5 gives the mode space. Choose any one lifting for each of its finitely many basis vectors. In particular \(E_0\mathcal G_0=0\) on **the cut generator**. The Cauchy traces of \(W_j\) are zero, and it equals \(r_j\) at late times. Both the gauge and equation columns in (10) are compact in time. The Laurent obstruction map on \((Z_j,0,0)\) gives the \(j\)-th basis vector by forward uniqueness. This pairs with the full adjoint generalized states, even for higher-order poles. It does not require the separate gauge sources to be independent.

Write \(\mathscr F\) for the fixed \(k\)-dimensional subspace of the three parameter and \(k\) source directions spanned by \((c_j,\mathbf e_j)\). From (7), at \(x=0\) a parameter at fixed magnetic flux contributes \(E_0(\chi v_0)\) and a source contributes \(D_0\theta\). Thus the differential on \(\mathscr F\) has exactly (10) as its finite columns. The additional magnetic direction has scalar output one. Its equation column includes the global \(\Omega\), with zero wave traces in (9). It is compact in time at the center since the entire moving family solves the equations at late times. At general \(x\) eliminate the scalar row first by setting \(\pi_m\) equal to the requested scalar and subtracting this multiple of the actual magnetic column. The remaining differential restricted to \(\mathscr F\) is square in the obstruction variables. We will use the same subspace at every point, including points lying outside this subspace.

### Lemma V1. A conditional count identity and an unconditional scalar subcount

Let \(n_A(\sigma)\) denote the dimension of the space of Laurent principal parts of a pencil \(A^{-1}\) at \(\sigma\), zero at regular points. Use subscripts \(P,Y,0\) for the full gauge-fixed wave operator, the vector wave \(-(\Box+\mathrm{Ric}^\sharp)\) on one-forms and the scalar wave \(-\Box\), respectively. Under the center hypothesis of §1, at every \(\Im\sigma\ge0\),
\[
                       n_P(\sigma)=n_Y(\sigma)+n_0(\sigma).       \tag{P1}
\]
The scalar contribution restricted to azimuthal number zero is exactly one at \(\sigma=0\) and zero elsewhere in this half-plane, independently of the center hypothesis.

**Proof.** With \(Y\) lowered when appropriate, the generator operator is
\[
 L_{\rm gen}=-C\mathcal G=
   \begin{pmatrix}-(\Box+\mathrm{Ric}^\sharp)&0\\
     -\operatorname{div}\iota_{(\cdot)^\sharp}F&-\Box\end{pmatrix}.
\]
Thus \(L_{\rm gen}=-L\) for \(L\) in P.2 and J.2. The overall sign preserves the graph, homogeneous chains and dimensions of inverse principal parts. The divergence of the trace reversal of \(2\nabla_{(a} Y_{b)}\) gives \((\Box+\mathrm{Ric}^\sharp)Y\) before the outer minus sign. The two diagonal blocks of the generator have Fredholm and contour theory by the same proofs F1–H4 and C1–C5, with the following replacement of the transport check. The scalar is transported constantly, and the vector is parallel. In the frame of T2 write \(Y^\sharp=u k+B+vN\) with \(B\) on the screen. Then
\[
 u'=-\kappa u-U\cdot B,\quad B'=-vU,\quad v'=\kappa v .
\]
The upper-block rescaling gives signed growth at most \(\eta\) at trapping and \(\kappa_i+\eta\) at a horizon. Indeed the diagonal rates there are \(-\kappa_i,0,\kappa_i\). The radial coercive bracket is at least \(s-\tfrac32-(10^{-6}+\eta)/.003>0\) for \(s\ge6\) and \(0<\eta\le10^{-6}\). The scalar can also be placed first to accommodate the strictly upper transport entry from the first-order coupling in \(L_{\rm gen}\). There is no need to change the trap expansion comparison. In particular these pencils have only finitely many nondecaying poles.

At fixed \(\sigma\) the graph of \(L_{\rm gen}\) is the product of the two diagonal graphs, because the coupling has order one. For the upper entry of the *solution* principal parts, projection to the vector entry is onto the vector principal parts, by solving the triangular system for arbitrary first input and zero second input. If the first solution entry is holomorphic, its first-order image is holomorphic in the target space and the remaining parts are precisely the scalar principal parts. Every scalar part occurs with zero first input. Thus \(n_{L_{\rm gen}}=n_Y+n_0\), even at a shared pole with longer chains.

The kernel of \(\mathcal G\) consists of the two orbit translations with their compensators, and constant scalar shifts. In fact \(\mathcal G(Y,\varphi)=0\) implies \(\mathcal L_Yg=\mathcal L_YF=0\). For real \(Y\) preservation of
\[
 (-F_{ab}F^{ab}+i F_{ab}(*F)^{ab})/2=(Q+iP)^2/(r-iaz)^4
\]
gives \(Yr=Yz=0\) in the open exterior. Use real and imaginary parts separately for complex generators. On a BL product chart the orbit and base blocks are orthogonal. The mixed Killing equations give zero base derivatives of the two orbit coefficients, since the orbit block \(G\) is invertible. Their derivative matrix \(J\) in the two orbit variables must satisfy \(GJ+J^tG=0\) for all base points. A nonzero such \(J\) is invertible, since \(GJ\) is a nonzero skew \(2\times2\) matrix, and would force all these orbit blocks to be proportional to one another. Near a polar cap the orbit determinant tends to zero while \(G_{tt}\) has a nonzero limit at fixed interior radius. Hence the proportionality fails and \(J=0\). Killing uniqueness propagates the resulting constant translations across the collars, since along every curve \((Y,\nabla Y)\) obey the linear Killing transport equations obtained by differentiating the Killing equation and commuting derivatives. Each translation preserves \(F\), hence \(-\iota_YF\) is closed and exact. Its \(dt\) component vanishes, so the compensating primitive is stationary. This proves the kernel description.

For each generalized generator mode \(\xi\), \(\mathcal G\xi\) is a generalized \(P\)-mode since \(E\mathcal G=0\) and \(C\mathcal G\xi=0\). Conversely, a pure-gauge mode \(u=\mathcal G\xi\) in \(\ker C\) of frequency \(\sigma\) satisfies \(L_{\rm gen}\xi=0\) and \((\partial_t+i\sigma)^k\xi\in\ker\mathcal G\) for some \(k\). At \(\sigma\ne0\) subtract \((i\sigma)^{-k}(\partial_t+i\sigma)^k\xi\) from \(\xi\), which leaves the image and the equation unchanged. At \(\sigma=0\) one more time derivative kills the stationary kernel element. In both cases the resulting generator is a polynomial mode. Lemma C3 identifies these spaces with principal parts. The center parameter map commutes with time translation acting trivially on the parameters, since the representatives are stationary and gauges translate to gauges. Therefore it vanishes on nonzero frequencies and the quotient by pure gauges has dimension three at frequency zero. At that frequency the kernel of \(\mathcal G\) on generator modes also has dimension three. The two dimensions cancel, proving (P1).

For the last assertion work on the exterior with an axisymmetric scalar \(u\). Its usual real energy tensor (sum for the real and imaginary parts) has divergence zero on solutions. The current associated to \(\partial_{t_*}\) has positive slice density except where \(du=0\), since one can replace this field in the contraction with the unit normal by the future timelike vector \(\partial_{t_*}+(\Omega_r-\Omega_0)\partial_\phi\). Indeed \(\partial_\phi u=0\) and the slice normal is orthogonal to \(\partial_\phi\). Positivity in the timelike contraction follows immediately by decomposing the derivatives in a unit normal frame and using \(2|u_n||d_Xu|\le |u_n|^2+|d_Xu|^2\). The conserved current itself uses the Killing field. On the horizons its outward flux is a positive smooth density times \(|K_i u|^2\), with \(K_i\) as in T5, since \(\partial_\phi\) is tangent to the cross sections. Stokes therefore bounds the slice energy at every future time by its initial value. An eigenmode with \(\Im\sigma>0\) is excluded, and a real nonzero frequency requires zero horizon values because its energy is constant and \(K_i u=-i\sigma u\).

For such a real frequency write \(u=e^{-i\sigma t_*}v(r,z)\). The scalar equation multiplied by \(\rho^2\) is
\[
 (D v_r)_r-2i\sigma\beta A_r v_r
      -i\sigma(\beta A_r)'v+\sigma^2 H_* A_r^2 v
       -\mathcal A_\sigma v=0,\qquad
 \mathcal A_\sigma=-\partial_z((1-z^2)\Theta\partial_z)
              +a^2\sigma^2(1-z^2)/\Theta ,
\]
where \(A_r=r^2+a^2,\ H_*=(1-\beta^2)/D\), and \(\beta\) is the radial chart function in T4. This follows by the divergence formula in the regular metric. The angular operator acts on the axisymmetric subspace of the smooth sphere with round measure and is the restriction of \(-\operatorname{div}_{S^2}(\Theta\nabla_{S^2})\) plus the displayed potential. It has a complete smooth orthonormal eigenbasis by self-adjoint elliptic theory. Projecting on each eigenfunction gives an ODE at \(r=1\) with indicial equation \(j(D'_1j-2i\sigma A_1)=0\). For a real nonzero frequency each positive integer coefficient is invertible in this recursion. Zero boundary value therefore gives zero Taylor series. For \(s=r-1\) the two-component vector consisting of a projected coefficient and \(s\) times its derivative solves \(sV'=B(s)V\) with bounded \(B\). Integrating the norm inequality gives \(|V(s_0)|\le(s_0/s)^{\sup\|B\|}|V(s)|\), so flatness gives vanishing, then ODE uniqueness extends it through the open exterior. At \(\sigma=0\), multiplication by \(\bar v\) and integration gives zero radial and angular energies directly, since \(D\) vanishes at both ends. Only constants remain. Lemma C8 extends both conclusions to the collars. A generalized chain at zero of length at least two would give \(u=t_* u_0+u_1\) with nonzero constant \(u_0\), by taking time derivatives. This has positive constant horizon flux for all times and finite initial energy, an impossibility. A longer chain at any excluded frequency would already give an eigenmode. This proves the scalar subcount. \(\square\)

### Lemma V2. Full scalar count by a barrier integral

On this block the only scalar wave pole in \(\Im\sigma\ge0\) is the simple pole of constants at zero. In particular (P1) reduces the conditional count on the full wave bundle to **one plus the vector count**.

**Proof. Step 1, the real axis.** Keep \(x,c\) fixed and allow all \(0\le a\le .21\) in event units for this proof. First consider \(a>0\). Since the scalar operator commutes with the axial circle, apply each azimuthal projection to a real-frequency mode. The axial number here is unrelated to the magnetic flux. The \(m=0\) assertion is proved in V1, independently of the center hypothesis. For \(m\ne0\) conjugation allows \(m>0\). Put \(E=\sigma+\Omega_0m,\ B=A_r E-a\Xi m\) and let the angular eigenvalue be \(\ell\). Explicitly the angular operator on this azimuthal sector is
\[
 -\frac{1}{\sin\theta}\partial_\theta(\Theta\sin\theta\,\partial_\theta)
       +\frac{(\Xi m/\sin\theta-aE\sin\theta)^2}{\Theta}.
\]
It is the restriction of a smooth self-adjoint elliptic angular operator on the round sphere. Indeed separate \(-\operatorname{div}(\Theta\nabla)\), a multiple of \(D_\phi^2\) with coefficient \((\Xi^2-\Theta^2)/(\Theta\sin^2\theta)\) smooth and nonnegative, a real multiple of \(D_\phi\) and a smooth potential. These coefficients depend only on \(\cos\theta\). Thus the angular projections onto a complete eigenbasis of the sector are available even at frequencies for which \(E=0\). For each coefficient \(v(r)\) in the regular chart, set
\[
 R(r)=e^{-i\int^r \beta B/D\,dr}\,v(r),\qquad \frac{ds}{dr}=\frac1D .
\]
In this formula \(\beta\) is the chart function in T4 and \(s\) runs from \(-\infty\) to \(+\infty\). Substituting \(e^{-iEt_{\rm BL}+im\phi_{\rm BL}}\) in the scalar divergence formula gives \(\partial_r(D\partial_rR)+(B^2/D-\ell)R=0\). The radial phase is exactly the change of starred coordinates. Equivalently
\[
 R_{ss}=V R,\qquad V=D\ell-B^2,\qquad
 (D v')'-2i\beta B v'-i(\beta B)'v+(H_* B^2-\ell)v=0.            \tag{P2}
\]
As in V1 the indicial equation at \(i=1,c\) is \(j(D'_ij-2i_{\mathbb C}\beta(i) B_i)=0\), where \(i_{\mathbb C}\) denotes the imaginary unit. Hence a nonzero radial coefficient has \(v(1)v(c)\ne0\). Otherwise the smooth recursion gives all zero jets at one end and the bounded-system argument of V1 gives the zero solution.

The current \(J=\Im(\bar R R_s)\) is constant. The limits of \(D v'\) vanish by regularity, so
\[
 J=-B_1|v(1)|^2=B_c|v(c)|^2 .
\]
The two values \(B_i\) cannot both vanish when \(a m>0\), since \(A_c>A_1\). Their signs must be opposite, which forces
\[
 0<\Omega_c m<E<\Omega_1m,\quad
 k_L=-B_1>0,\quad k_R=B_c>0,\quad J>0.
\]
Write \(\delta=c-1,\ y=(r-1)/\delta\). On this path \(\Xi<1.013\) and \(a/(1+a^2)\) is increasing. Consequently \(E<.205m\), \(0<B'=2rE<.423m\), \(k_L+k_R<.423\delta m\), and \(|B|\le .423\delta m\max(y,1-y)\). The round angular energy of a mode with this azimuthal number is at least \(m(m+1)\) times its \(L^2\) norm squared. This follows, for example, by expanding the nonnegative integral of \(|\partial_\theta u-m\cot\theta\,u|^2\sin\theta\) and integrating the mixed term, using vanishing at the axes. Since \(\Theta\ge1,\ \Xi^2/\Theta\ge1\), dropping the nonnegative quadratic term in \(aE\) gives
\[
 \ell\ge m(m+1)-2a\Xi mE>.91m^2+m .
\]
The elementary geometric bounds \(D''<-1.30,\ K>.69\) hold along this path as checked in Step 3. Thus
\[
 V''(r)=D''\ell-8r^2E^2-4EB<0
\]
by \(4|EB|\le4(.205)(.423)\delta m^2\). The potential is negative at the endpoints. On \(y\in[.23,.77]\) we have
\[
 B^2/D\le .26 m^2\,\frac{\max(y,1-y)}{\min(y,1-y)}<.91m^2 .
\]
Hence \(V>0\) on this central interval and has exactly two simple roots, at \(s_L,s_R\) in the increasing \(s\) coordinate. It rises on the entire left negative interval and falls on the right one.

**Step 2, the transfer inequality.** The function \(|R_s|^2-V|R|^2\) has derivative \(-V_s |R|^2\). Its two end limits are \(2k_L J,2k_R J\), respectively. Monotonicity on the negative intervals therefore implies
\[
 |R_s(s_L)|^2\le2k_LJ,\qquad |R_s(s_R)|^2\le2k_RJ .
\]
Let \(M\) be the real \(2\times2\) transfer matrix of (P2) on \([s_L,s_R]\) for the column \((R,R_s)\). Taking the imaginary part of \(\overline{R_s(s_L)}R_s(s_R)\) gives \(-M_{21}J\). The two derivative bounds yield \(|M_{21}|\le2\sqrt{k_Lk_R}\). On the other hand the real solution with initial values \((1,0)\) stays at least one, since its second derivative is \(V\) times itself and \(V\ge0\). Consequently
\[
 \begin{aligned}
 M_{21}&\ge\int_{s_L}^{s_R} V\,ds
 \ \ge\ \delta\big[.54(.91m^2+m)-.52m^2(\log(50/23)-.27)\big]\\
 &>.423\delta m\ >\ k_L+k_R .
 \end{aligned}
\]
The central integral used \(V\,ds=(\ell-B^2/D)dr\) and twice the integral of \((1-y)/y\) from .23 to .50. For the last line \(\log(50/23)<.8\) follows already from the cubic Taylor lower bound on \(\exp(.8)\). This contradicts the upper bound. Vanishing of all angular coefficients on the exterior gives the same conclusion on the product by C8. The argument excludes real modes also near the two synchronous endpoints, where an estimate requiring division by a uniform lower bound for \(k_L\) or \(k_R\) could fail.

**Step 3, continuation from zero rotation.** Here are the uniformity checks for using F1–C7 on the enlarged scalar family. We have \(3.4963\le W\le3.63\). The factor bounds
\[
 .69<.78(3.22)/3.63\le K\le .82(3.28)/3.4963<.77,\quad
 K'\le 4.09/3.4963<1.17,\quad K''\le2/3.4963<.573
\]
hold in the exterior and give \(D''\le-1.38+2(.03)(1.17)+.03^2(.573)/4<-1.30\). In the extended chart \(.68<K<1\) by the same factors with \(r\in[.9997,1.0303]\), and \(A_r\ge.9997^2\). At the maximum, the logarithmic derivative test for the chart now gives
\[
 -.017<.03(1/.82+1/3.28-2(1.03))\le\tau<0
\]
using \(1/.78+1/3.22-2/1.105<0\) for the sign. Thus \(|y_0-.5|\le.017/8<.003\) and \(|\delta^2KH_*-4|\le2(.017)(1.02)+.017^2/4<.04\). The angular bound and all double-root inequalities through \(.329\delta<\sqrt D<.439\delta\) in T4 are unchanged. In the frequency comparison replace .307 by .308 and the lower bound on \(A_{r_0}\) by 1. This gives
\[
 (.329-2(1.03)(.308)(.225))/1.105>.16,\qquad
 .439+2(1.03)(.308)(.225)<.60.
\]
The time-speed lower bound becomes 75, the upper remains 340 and the lower bound on surface gravity remains .003. The scalar skew part before the frequency shift is zero. Therefore F1–C7 apply with the same strip, compactness and order threshold, including at \(a=0\). No subsidiary estimate is used on the extra path.

At \(a=0\) the slice energy argument from V1 works without the axial restriction because the stationary field itself is timelike in the exterior and is the generator on each horizon. There are no growing eigenmodes. At a real nonzero frequency the same horizon flux and Frobenius argument excludes all angular numbers. At zero, integration by parts on the exterior gives constants and the flux argument excludes a longer chain. At \(a>0\), Steps 1–2 and V1 leave only the constant eigenfunction on the real axis. A longer chain would project to a longer axisymmetric chain by axial averaging, since its highest term is constant. For every path member the real-axis multiplicity is therefore exactly one. By C5–C7 the total multiplicity in \(\Im\sigma\ge0\) is locally constant along the path. Indeed choose disjoint contours about all growing poles strictly above the axis and a small disk around zero with just this single dimension. The disk stays occupied by the constant mode. The compact remainder of the closed upper region stays regular by F6, with the noncompact ends handled uniformly by F5 and H4. Connectedness now gives total multiplicity one on the entire path. This proves V2. \(\square\)

Compactness gives a qualitative uniform scalar strip below the real axis with only that pole, by the same local-contour argument and a finite cover. The vector count and a numerical gap for the gauge-fixed wave operator remain undetermined. The rational inequalities along this path and the transfer comparison are checked in analysis/check.py. The full rank \(k\) in (10) is still defined by the contour space.

## 6. Smoothness and quantitative column bounds

Use the norms
\[
 |v|_{s,r}=\|e^{rt}v\|_{\bar H^s(\mathcal O)},\quad
 \|(f,h_0,h_1)\|_{s,r}=|f|_{s,r}+\|h_0\|_{\bar H^{s+1}(X)}
                                      +\|h_1\|_{\bar H^s(X)} .
\]
Call the spaces \(X^s_r,Y^s_r\), with bundle understood. Use extendibility at the finite faces, smooth fixed densities on \(X\), and \(dt\) at infinity. Write \(|x|_s=|p-p_0|+|\beta|+|w|_{s,\alpha}\), and \(\|y\|_s\) for the \(Y^s_\alpha\) norm plus the scalar. Superscript \(\infty\) means intersection over all orders. We can use equivalent monotone Hilbert norms by taking restriction norms in fixed charts from the full Bessel potential scales, combining finitely many local components in squares. Products with finite coordinates have the same property.

These smooth intersections also give tame Fréchet spaces in the graded-space sense. After multiplication by the weight and fixed chart extension, decompose the full Euclidean Fourier transform into disjoint annuli \(e^j\le\langle\xi\rangle< e^{j+1}\), \(j\ge0\). Send each piece to a copy of the same \(L^2\) space by extending by zero. The sequence norm \(\sum_j e^{sj}\|v_j\|_2\) is bounded by the order \(s+1\) norm by Cauchy–Schwarz. Conversely projection onto the respective annuli followed by summation and inverse Fourier transform is bounded into order \(s\) by that sequence norm. Restriction, chart reassembly and undoing the weight give a tame left inverse. This also applies to the two shifted spatial trace scales (shift the Fourier multiplier for the displacement).

For clarity, a single extension for all these orders can be constructed explicitly. On \(x\ge0\), use \(u\) itself and on \(x<0\) set
\[
 Eu(x,x')=\sum_{j\ge0}a_j u(-2^jx,x'),\qquad
 a_j=\prod_{\ell\ge0,\ \ell\ne j}\frac{1+2^\ell}{2^\ell-2^j}.
\]
For finite products \(\ell\le N\) denote the coefficients by \(a_{j,N}\), set to zero for \(j>N\). The factors above \(j\) have a uniformly bounded absolute product by convergence of \(\prod_{k\ge1}(1-2^{-k})^{-1}\) and \(\prod_{\ell\ge0}(1+2^{-\ell})\). Below \(j\), extracting \(2^{\ell-j}\) gives \(|a_{j,N}|\le C 2^{-j(j+1)/2}\) with a uniform constant by the same products. Finite Lagrange interpolation at 1 on the nodes \(-2^j\) gives \(\sum_{j=0}^N a_{j,N}(-2^j)^k=1\) for \(0\le k\le N\). Dominated convergence gives the same moments for \(a_j\) at every \(k\). Smooth traces therefore match to every order and the order \(k\) derivative norms on the other side cost at most \(\sum_j |a_j|2^{jk-j/2}\) times the order \(k\) norm. This proves bounded extension for integer orders by density. Apply interpolation on full Euclidean space to extension after restriction and take the infimum over extensions to obtain the real orders. Fixed cutoffs and successive coordinate extensions treat corners. This is the half-space extension construction of Seeley in dyadic form.

Let \(\mathcal M_x=D\Phi(x)\). Write
\[
 \mathcal M_x(\delta w,\delta{\rm fin})
   =\big((P_p+L_x)\delta w,\gamma_0\delta w,0\big)
           +\mathcal C_x\,\delta{\rm fin} .                          \tag{11}
\]
Here finite coordinates are written last for ease of reading. \(L_x\) is the order at most two coefficient difference, with real scalar principal part. All its coefficients are measured as independent arrays. The columns \(\mathcal C_x\) are obtained by (7) and the product rule in (6), with the fixed scalar row. Write \(Z_x=\mathcal C_x|_{\mathscr F}\) with zero scalar row suppressed, and \(Z^m_x\) for the wave data part of its full magnetic column. For a finite array of columns use the maximum of the data norms. There is a fixed low order \(b_0\) (one may start with 10 for these composition bounds) such that, on a small low ball, \(s\ge b_0\),
\[
 \begin{aligned}
 \|L_x\|_{\mathrm{coeff},s,\alpha}+
 \|\mathcal C_x-\mathcal C_0\|_{s}
          &\le C_s |x|_{s+2},\\
 \|\Phi(x)\|_s&\le C_s |x|_{s+2},\\
 \|D^j\Phi(x)[v_1,\ldots,v_j]\|_s
 &\le C_{s,j}\left((1+|x|_{s+2})\prod_i|v_i|_{b_0}+
              \sum_i |v_i|_{s+2}\prod_{\ell\ne i}|v_\ell|_{b_0}\right),
                  \qquad j\ge1.
 \end{aligned} \tag{12}
\]
The coefficient and column maps obey the analogous positive derivative bounds. For example their differences have bound
\[
 C_s\left(|x'-x|_{s+2}+
 (1+|x'|_{s+2}+|x|_{s+2})|x'-x|_{b_0}\right).
\]
In operator differences include \(P_{p'}-P_p\) as a smooth stationary multiplier on \(X^{s+2}_\alpha\), bounded by \(C_s|p'-p|\). This last term is generally not a decaying coefficient.

Here are details of the cancellations and estimates. Before time 2 all purely prescribed terms and their finite derivatives have bounded norms on a fixed slab. On the tail, in each regular chart, \(\mathcal N\) is a smooth function of \(p\) and the jets \(j^2w\) with smooth spatial coefficients, zero at \(j^2w=0\) for **every** \(p\). Consequently all its pure parameter derivatives vanish there too. Its \(w\)-linearization at zero is \(P_p\). Subtracting these zero-jet values gives a sum of jet components times smooth functions, by integration along \(s'\mapsto s'j^2 w,\ 0\le s'\le1\). This treats in particular the magnetic column, where \(\Omega\) alone would have a stationary effect. The source columns are \(D_{g,p}\theta_j\), compact in time, retaining the actual connection. The perturbation of a source column and the mixed terms \((\delta D)\theta(\beta)\) obey the same bounds.

Apply the Sobolev product and smooth composition estimates in four dimensions on bounded overlapping slabs, placing the exponential on a decaying factor. For example a high coefficient on a slab times a low decaying jet is controlled by the weighted high norm of that coefficient's decaying part times the *unweighted* bounded low jet, plus the smooth stationary term times the weighted jet. Square summation uses bounded overlap. The denominators of actual and reference metrics stay uniformly away from degeneracy in regular frames. Ordinary trace with \(s+2\) controls both rows. Repeating the product rule proves (12), including continuity of the derivatives by the next derivative on line segments. This proves smooth tameness and the quantitative column estimates. We use independent rough arrays in the linear argument and pull them back by (12), avoiding an equal-order Lipschitz assumption on a quasilinear coefficient map.

## 7. A single-weight inverse at nonsolutions

We give the argument in detail because the projection at the stationary center by itself does not invert a moving operator. Fix \(x\) and abbreviate \(L=L_x,\ Z=Z_x\). Write \(A_s\) for the \(X^s_\alpha\) norm of the coefficients of \(L\) and \(B_s\) for the \(Y^s_\alpha\) column norm of \(Z-Z_0\). In this section \(Z_0\) denotes the array (10) in the chosen coordinates. Work first with these arrays as independent inputs, smooth on the weighted scales. We seek
\[
     ((P_p+L)v,\gamma_0 v)+Zc=a,\qquad c\in\mathscr F.               \tag{13}
\]
The three wave data in \(a\) are unrestricted. A small coefficient hypothesis below is imposed only at one fixed order.


### 7.1. Growth for the full system

Here \(b_*=64\). The numerical slack is convenient for placing local products on bounded slabs. The following two estimates have different hypotheses. First, for the unrestricted forward problem there exists a **single** \(r_{\rm in}<0\) such that at every integer \(n\ge65\)
\[
 |R_x(a)|_{n,r_{\rm in}}
 \le C_n\{\|a\|_{n,r_{\rm in}}+(1+A_n)\|a\|_{64,r_{\rm in}}\}.       \tag{14}
\]
Second, for each fixed \(\beta>0\), for a solution already in \(X^\infty_{-\beta}\) of
\(((P_p+L)v,\gamma_0v)=a\), at every integer \(n\ge65\),
\[
 |v|_{n,-\beta}
 \le C_{n,\beta}\{\|a\|_{n,-\beta}
           +(1+A_n)(\|a\|_{64,-\beta}+|v|_{64,-\beta})\}.             \tag{15}
\]
Neither estimate requires high-order smallness. We prove both to distinguish a free forward solution from a trial solution whose bad asymptotic coefficients have already been suppressed. The second estimate permits a short route to the inverse with a loss independent of \(1/\alpha\).

Our method uses stationary *smooth* commutants applied to the perturbed equation. The price for estimating the perturbation without a rough symbol expansion is a small multiple of the **global** highest norm on a sufficiently late tail. This error is used only in an a priori inequality. The passage to free evolution in (14) and the existence step for the inverse use separate limiting arguments.

#### Lemma G1. Slab estimates with one high factor

On each finite fixed time interval, the \(H^n\) norm of \(v\) and its spatial energy of order \(n\) at each slice are bounded by
\[
 C_n\{\|a\|_n+(1+A_n)\|a\|_{64}\}.
\]
In this lemma norms on a fixed slab can be unweighted. At order 64 one can use just the low data with a uniform constant for bounded small \(A_{64}\). There is also an exit estimate. For a solution \(U\) of a conjugated equation on the full time cylinder, supported away from the past, write \(f\) for the conjugated forcing, \(J\) for a terminal radial strip strictly inside one collar, and \(J_0\) for an overlapping interior incoming strip. Then
\[
 \|U\|_{H^n(J)}\le C_n\big(
       \|f\|_{H^{n-1}}+\|U\|_{H^n(J_0)}
      +(1+A_n)\|U\|_{H^{64}}\big).
                                                               \tag{G1}
\]
These estimates allow conjugation by a positive time multiplier whose logarithmic derivative and its derivatives have fixed bounds at each order. Only those bounds enter the conjugated estimates.

**Proof.** Divide by the nonzero double normal coefficient. On a time slab write the normalized operator in lapse and shift form, with \(D=\partial_t+X^i\partial_i\) and principal part \(D^2-H^{ij}\partial_i\partial_j\), \(H\) positive definite. The wave energy for each component is equivalent to the integral of \(|Du|^2+H^{ij}\langle\partial_i u,\partial_j u\rangle+|u|^2\). Indeed \(D\) is the timelike normal up to a positive factor. Multiplying by \(Du\) and integrating by parts gives boundary flux with outward normal \(\nu\) equal, up to a fixed positive density factor, to
\[
 X^\nu(|Du|^2+H^{ij}\langle\partial_i u,\partial_j u\rangle+|u|^2)
       -2\Re\langle Du,H^{\nu j}\partial_j u\rangle .
\]
This is nonnegative since strict outflow gives \(X^\nu>\sqrt{H^{\nu\nu}}\). The sign follows also by maximizing spatial speed towards the interior in the null cone of the normalized symbol. The bulk errors contain first derivatives of principal coefficients and bounded lower coefficients. Smooth frame derivatives are included in these errors. The sum over all 14 components therefore obeys the ordinary energy inequality with the same principal flux. Partitions can be differentiated with bounded costs, or one can use a fixed smooth bundle connection.

For the commutations solve for \(\partial_t^2v\) first, using the normalized coordinate coefficients before completing the square with \(D\). Differentiate tangentially up to \(n-1\) times. A principal coefficient commutator consists of products \(\partial_x^j a'\,\partial_x^{n-1-j}\partial^2 v\), \(1\le j\le n-1\), with at most one time derivative of \(v\). Tangential Sobolev multiplication on each slice bounds its \(L^2_x\) norm by
\[
 C_n\big(\|a'\|_{C^1_x}\,\mathcal E_n(t)
       +\|a'\|_{H^{n-1}_x}\,\mathcal E_{10}(t)\big),
 \qquad
 \mathcal E_j=\|v\|_{H^j_x}+\|v_t\|_{H^{j-1}_x}.
\]
This follows from the integer product estimate applied to the first derivative of the coefficient and the two derivatives of \(v\), distributing at most \(n-2\) more derivatives. Lower rows satisfy the same bound. The normalized forcing obeys the same tame product estimate with its unmultiplied \(H^{n-1}\) and low norms. The coefficient norms in the second term are integrable over this fixed interval by Cauchy–Schwarz. Inversion of the double normal coefficient obeys these same bounds by smooth composition on a fixed nondegenerate set. Gronwall first at 10 using the uniform low coefficient bound and then at \(n\) proves the spatial energy assertion.

Here are details on recovering the joint derivatives. Replace every occurrence of \(v_{tt}\), starting with the largest time order, by the normalized equation. The recursion ends since each replacement decreases time order at fixed total order. Each term contains derivatives of normalized coefficients, and either a spatial derivative of \(v\) or \(v_t\), or a derivative of the forcing. The sum of derivative orders is at most \(n\) counting the derivative in \(v_t\), and derivatives falling on coefficients or forcing have order at most \(n-2\). Put a factor with the most derivatives in \(L^2\) and the rest in \(L^\infty\), using at most three additional orders for the latter factors and the spatial energy supremum for the \(v\)-factor. Every factor placed in \(L^\infty\) has at most \(n/2\) distributed derivatives, so three additional orders fit even in \(n-1\) for \(n\ge65\). Use the already bounded energy at order 10 and, if needed, the same tangential energy argument at orders through 32 for the low factors. More explicitly interpolate between orders 32 and \(n\), counting \(v_t\) as one derivative. With one factor above the low threshold, its required order is at most \(n\). With \(m\ge2\) factors above it, the sum of indices above 32 is at most \(n+3m-32m\le n-32\). Thus the sum of high exponents is at most one. Weighted arithmetic–geometric mean leaves one high factor at a time. This gives the asserted joint bound. The low estimate itself follows by the same reasoning, since coefficients through order 64 are bounded. Zero-order smooth functions of the coefficients, including the frame, may be treated as bounded multipliers plus their Sobolev perturbations.

For (G1), take the outward radius as time on a slightly larger closed collar, with tangential variables \((t,\omega)\in\mathbb R\times S^2\). Cut \(U\) to zero initially, with transition inside \(J_0\). There is no tangential boundary. In the tangential energy calculation the high commutator factor \(\mathcal E_{10}\) is bounded by the joint \(H^{64}\) norm by the trace inequality. The forcing of the cutoff equation contains one derivative of \(U\) in \(J_0\), and its high coefficient factors are paired only with this low norm. In the normal derivative recursion every low spatial energy of the state is likewise bounded by the joint \(H^{64}\) norm. Low norms of \(f\) needed there are bounded by the equation through order 32 using that same joint norm. In using only \(H^{n-1}\) for \(f\), charge one additional derivative in the interpolation count for each differentiated forcing factor, which occurs only once, with at most \(n-2\) derivatives. The slack in the displayed count allows this. The stationary part of any coefficient on the infinite cylinder is estimated by its bounded derivatives, leaving only the perturbation in the high Sobolev norm. The conjugation contributes bounded smooth multipliers of the stated orders. This proves (G1) by the same integrations, using density for finite-energy inputs on the unbounded tangential manifold. \(\square\)

#### Lemma G2. A perturbation estimate for stationary commutants

First take \(U\) smooth with finite Sobolev norms of all orders, as a joint space-time unknown on \(\mathbb R\times X\) and \(D_U\) for its global \(H^n\) norm. Let \(\mathcal L\) be an order-two perturbation with real scalar principal symbol. Suppose that on the part of the cylinder under consideration its arrays, extended after cutoff, have \(H^{64}\) norm \(\delta\) and \(H^n\) norm \(A'_n\). The cutoff must preserve the coefficients near both base projections of the kernel support. We estimate the skew expression initially for smooth fields. Its symmetric real bilinear polarization then extends by continuity in \(H^n\), without separately defining either raw pairing at that order. For G3 it suffices to approximate in \(H^{2n+2}\). For any fixed self-adjoint smooth matrix commutant \(K\) of order \(2n-1\) with interior spatial base support, uniform symbol bounds and bounded kernel propagation in the base, we have
\[
 |2\Im\langle \mathcal L U,K U\rangle|
 \le C_n\big(\delta D_U+A'_n\|U\|_{H^{64}}\big)D_U .                \tag{G2}
\]
Also \(\|\mathcal L U\|_{H^{n-2}}\le C_n(\delta D_U+A'_n\|U\|_{H^{64}})\).

**Proof.** The second inequality is the ordinary product estimate. For the first use interior charts, a fixed positive pairing and half-densities. Modulo order \(2n-2\), write \(K=\sum B^*T B\) with \(B\) smooth scalar differential of order \(n-1\) and \(T=T^*\) of order one. In each chart take all Cartesian derivatives of that order with multinomial weights, so the sum of their squared symbols is \(|\xi|^{2n-2}\). Divide the localized symbol of \(K\) by this quantity at high frequencies, take a self-adjoint quantization, and insert cutoffs equal to one on the symbol support. The lower remainder maps \(H^n\) to \(H^{2-n}\), so it is covered by the second inequality. The product rule and the \(H^{n-2}\) tame product bound applied to \((\partial a')\partial^2 U\) with distributed derivatives show
\[
 \|[B,\mathcal L]U\|_{L^2}
       \le C_n(\delta D_U+A'_n\|U\|_{H^{64}}).
\]
Cutoff derivatives and lower-order terms have the same bound. Pair this against \(T BU\) in \(L^2\). For the remaining term put \(w=BU\). The skew pairing reduces to \(\mathcal L^*T-T\mathcal L\) on \(w\). Its norm \(H^1\to H^{-1}\) is \(O(\delta)\). Indeed write the principal part in divergence form, moving a coefficient derivative to the order-one rows. For the latter, pair \(\mathcal L_1 w\) against \(Tw\) in \(L^2\). For the principal part, commutators with derivatives are of order one and a commutator with a scalar coefficient is bounded on \(L^2\) by \(C\|a'\|_{H^{64}}\). For the last bound, in a compact chart expand the coefficient in Fourier variables. Conjugation of \(T\) by \(e^{i x\cdot\theta}\) translates its symbol in \(\xi\). The symbol difference and each fixed number of its derivatives are bounded by \(C|\theta|\) by the mean value formula since the differentiated symbol has order zero. The order-zero \(L^2\) bound and \(\int |\theta||\widehat a'(\theta)|\,d\theta\le C\|a'\|_{H^{64}}\) give the claim. Localizing to overlapping unit time slabs and summing squares is legitimate by bounded kernel propagation. Frame and density terms are of order at most one. This proves (G2). In particular no \(H^{n+1}\) norm is needed on its right. \(\square\)

#### Lemma G3. A high-order estimate on the cylinder

Let \(w>0\) be a time multiplier, \(b(t)=-(\log w)'\) with \(0<\beta\le b\le B'\), and assume uniform bounds on its derivatives. Write \(P^w=wP_pw^{-1}\). If \(U\) is smooth with all Sobolev norms finite on \(\mathbb R\times X\) and vanishes on an initial half-cylinder, then for integer \(n\ge65\)
\[
 \|U\|_{H^n}
 \le C_n\big(
       \|(P^w+\mathcal L)U\|_{H^{n-1}}
      +(1+A'_n)\|U\|_{H^{64}}\big) .                               \tag{G3}
\]
Here \(\mathcal L\) is as in G2 with \(\delta\le\delta_n\), and the constants are uniform with the displayed profile bounds and fixed \(\beta,B'\). This is an estimate on *space-time*, at every real direction of the joint cotangent variables.

**Proof.** Write \(f=(P^w+\mathcal L)U\), \(D_U=\|U\|_n\) and \(D_0=\|U\|_{64}\). We describe the local commutants, the error carried through each of them, and the order in which the estimates are used. All smooth quantizations are uniformly properly supported with kernels cut off at bounded base distance. On the full cylinder ordinary symbol estimates follow by summing estimates in translated overlapping unit charts. Operators with base support a positive distance inside the spatial faces may be realized with kernels supported on the interior on both sides. A truncation at very large positive time can first be used in integrations by parts and then removed, since all the norms are finite.

Use \(p_{\rm M}\) for the *joint homogeneous* symbol as in F1, after the positive multiplication \(M\) there. The temporal covariable is \(-\tau\) in event units. Passage from reference units rescales the logarithmic slope by \(L/L_0\in(1/2,2)\). The imaginary subprincipal form in the signed direction \(e=\operatorname{sgn}H_{p_{\rm M}}t_*\), after changing the bundle metric as in T3, is
\[
 e\,W_b=e\,(W_0-b_{\rm ev}(t)H_{p_{\rm M}}t_* I).
\]
Indeed \(wD_tw^{-1}=D_t-ib\) and differentiating \(b\) only contributes at order zero. The smooth positive matrix of T3 can equivalently be placed in the principal symbol of the commutant. The \(H_{p_{\rm M}}\) derivative of that matrix then gives exactly its derivative term in (T8). Fix \(0<\eta<\min(10^{-6},\beta/8)\) in T3, keeping the finite damping parameters fixed. In particular on the whole normalized trapped set
\[
 eW_b\le -(\beta/2-\eta)|H_{p_{\rm M}}t_*| I
\]
in this metric. There is a common neighborhood with strict negativity on the cosphere. Compactness, the time orientation and bounded \(B'\) give uniformity, even if \(\beta\) is very small. No quantitative lower bound on \(\beta\) is used.

For every smooth signed commutant below, of order \(2n-1\), the skew pairing with \(P^w\) is bounded by
\[
 C_n\big(D_U\|f\|_{n-1}+\delta D_U^2+A'_nD_0D_U\big)
\]
by duality and G2. Multiplication by \(M\) and the smooth pairing changes preserve those bounds. Lower terms of the calculus and matrix sharp Gårding cost \(C_n\|U\|_{n-1/2}^2\). Thus each local squared order \(n\) norm can be estimated with these errors plus its specified incoming norm squared. Elliptic directions cost at most
\[
 C_n\big(\|f\|_{n-2}+\delta D_U+A'_n D_0+\|U\|_{n-1}\big)
\]
in the unsquared norm by the stationary principal parametrix and the second estimate of G2. All constants here describe a finite collection of smooth commutants for the stationary geometry and may depend on \(n,\beta,B'\), on finitely many bounds for derivatives of \(b\), and on the chosen parameter patch.

At the source conormals repeat F3 with \(d=|\nu|^{-1}\) and \(q=d^2(\mathcal L_{\rm ang}+E^2)\), where \(\mathcal L_{\rm ang}\) is the angular integral denoted \(L\) in F1. Now \(q\) controls the time ratio as well as both angular ratios, while both integrals commute with the full symbol. Hence the same decreasing cutoff provides the favorable sign. The strict radial sign at order \(n\) follows from
\(n-\tfrac12+b_{\rm ev}/\kappa_i-\tfrac14>0\). There is no incoming term. On any compact finite orbit segment in the projected cosphere away from the critical sets use the flow-box commutant of F3a with \(j=n\), where the projection drops the time *base* variable and retains the time covariable. The projected field is nonzero there. At \(\tau\ne0\) this follows by normalizing \(|\tau|=1\) and using the nonzero spatial fiber differential from F1. At \(\tau=0\) use the homogeneous test in F1. All cutoffs are independent of base time. The absolute bound on the lower-order matrix along the segment is uniform for all allowed \(b\), so the exponential in the box absorbs it. This estimate carries an incoming term.

At trapping \(\tau\ne0\). Normalize by \(|\tau|\), and take the functions \(x,y',\mathfrak p\) of H1 on the normalized joint cone, extended with degree zero off it. Use as commutant the signed square of
\[
 |\tau|^{\,n-1/2}\chi_x(x)\chi_y(y')\chi_p(\mathfrak p)
\]
with its positive bundle metric and a smooth small-frequency cutoff. All three \(\chi\)'s equal one on smaller intervals and decrease outwards. The frequency factor is elliptic there **and has zero Hamilton derivative**. Thus its logarithmic derivative creates no order-dependent term. The derivatives of \(x,y'\) have opposite signs as in (H1) with the positive speed factor \(|\tau|\), and the normalized energy is conserved. The \(x\)-transition gives a nonpositive contribution. Only the \(y'\)-transition costs an incoming norm. The strict matrix bound above supplies the coercive term on the smaller tube. This is a one-sided estimate at a growing weight, so no propagation of regularity through a positive-weight threshold at the perturbed trap is involved.

By F1 and H1 the characteristic part of that last transition is disjoint from the entire tail trapped in the past. It is compact, and every such point reaches the open source neighborhoods backwards in finite rescaled time. First control that transition by the source, elliptic and finite-segment estimates. Then use the trapped estimate. On the remaining closed interior substrip, every backward ray enters either the source neighborhoods or the controlled trapped tube. Compactness gives a finite collection of the preceding estimates, without an iteration around a trapped orbit. Each chosen segment and each open margin persist for nearby parameters. This can be done on a compact physical neighborhood using the strict geometric inequalities of T4–T5, including the open bounds used to construct the normal directions. Cover the two final strips by (G1), with the incoming strips among the controlled interior sets. Adding the resulting finite estimates gives
\[
 D_U^2\le C_n\big(
   \|f\|_{n-1}^2+(1+A'_n)^2D_0^2+
   \|U\|_{n-1/2}^2+
   D_U\|f\|_{n-1}+\delta D_U^2+A'_n D_0D_U\big)
\]
for \(\delta\le1\). Interpolate the half-order error between 64 and \(n\) and use Young's inequality with arbitrarily small coefficient on \(D_U^2\). Then choose \(\delta_n\) sufficiently small and absorb. This proves (G3). \(\square\)

#### Lemma G4. One fixed line at all orders

Equations (14) and (15) hold on a single low coefficient ball. In (15), the constants may depend on \(\beta\).

**Proof.** First suppose \(w v\) has all joint Sobolev norms finite, with \(w(0)=1\) and the profile bounds of G3. Choose \(T_n\ge3\) and a translate \(\chi_n\) rising from zero to one on \([T_n,T_n+1]\). Apply G3 to \(U=\chi_n wv\), extended by zero to the past. For \(\mathcal L\) take the conjugated perturbation times a second cutoff rising earlier and identically one from \(T_n\) onwards. Its order 64 norm is at most \(C_n e^{-\alpha(T_n-2)} A_{64}\) by the product rule and its order \(n\) norm is at most \(C_n A_n\). Thus for bounded \(A_{64}\) we can choose \(T_n\) in advance, independently of the point in the ball, to meet \(\delta_n\). The commutator with \(\chi_n\) is first order on a fixed slab. By G1 and the tame product estimate it costs at most
\[
 C_n\big(\|a\|_{n,w}+(1+A_n)\|a\|_{64,w}\big)
\]
in \(H^{n-1}\), writing the forcing weights with \(w\) instead of \(e^{rt}\). Norm equivalence on \([0,T_n+2]\) is uniform for the stated profiles. The same bound handles \(1-\chi_n\) in the solution. This proves (15) with \(w=e^{-\beta t}\), as well as its profile version with \(\|wv\|_{64}\) on the right. The cutoff time, the constants and the commutants may depend on the high order. The coefficient neighborhood and \(\beta\) are unchanged.

For free evolution fix a common bound \(K\ge1\) on the unit-slab low evolution in spatial \(H^{64}\times H^{63}\) and joint \(H^{64}\) with forcing \(H^{64}\). The proof of G1 at order 64 uses exactly these trace orders. This is uniform by the fixed low ball. Choose \(B>\log(2K)+1\). The recursion for the spatial norms at integers has the form \(E_{j+1}\le K(E_j+\|f\|_{64,[j,j+1]})\). Multiply by \(e^{-B(j+1)}\), take the \(\ell^2\) norm of the resulting convolution with the summable geometric kernel, and apply the slab bound once more. This gives
\[
 |v|_{64,-B}\le C\|a\|_{64,-B}.
\]
Weights are equivalent with uniform constants on translates after extracting \(e^{-Bj}\). Ordinary integer Sobolev norms are the joint derivative norms here, so no matching-time jump is introduced for a smooth solution.

For the upgrade fix \(n\), with smooth coefficients on the weighted scale and first take smooth compact-time data. For each fixed order \(m\) the free solution has at most exponential growth in \(H^m\) on translated slabs, with exponent depending only on \(m\) and the stationary patch. Indeed at sufficiently late times the order \(m+64\) perturbation on each slab has norm below one, since the fixed smooth array decays. Apply the finite-order unit-slab estimate from then on. Only the prefactor and start time can depend on the high norms. Take \(m\ge 2n+6\), and choose \(B'>B\) above this exponent. Use
\[
 w_R(t)=\exp\{-Bt-(B'-B)h(t-R)\},\qquad h'=0\ \text{on }(-\infty,0],
 \quad h'=1\ \text{on }[1,\infty),\quad 0\le h'\le1,\quad h(0)=0
\]
with a smooth fixed transition. Then \(w_Rv\) has all the finite orders used in G2–G3 at this \(n\). The proof there only needs the integrations by parts and the bounds through order \(2n+2\), or follows by ordinary smooth approximation in that order. The profile bounds are uniform in \(R\), and \(e^{Bt}w_R\) is uniformly bounded with all derivatives. Apply the profile version of (15), substituting the preceding low bound. On every fixed finite cylinder \(w_R=e^{-Bt}\) eventually. Let the cylinder length increase. Monotone convergence of the integrals of the squared integer derivatives proves (14) with \(r_{\rm in}=-B\). Compact-time approximation of the forcing in the two data norms and finite-slab uniqueness give the result for general data. At finite coefficient order \(n\), approximate the arrays in \(X^n_\alpha\) by smooth ones preserving scalar reality and the low inequalities, use the same bounds, and pass weakly on slabs. Coefficient convergence in \(C^2\) on slabs identifies the equation, and finite-slab uniqueness identifies the limit. Weak lower semicontinuity gives (14) at that order. An order-dependent exponent \(B'\) was used only to justify the integration and has disappeared from the weight. \(\square\)

### 7.2. The finite control and the low estimate

Choose the depth \(\alpha\) of C7 and write \(\beta=\alpha/2\) in §§7.2–7.3 only, distinct from the vector of gauge sources in §3. We use exactly three weights \(-\beta,\beta,\alpha\). The cluster above \(\Im\zeta=-\beta\) is the same as the one above \(-\alpha\). Denote its rows in the coordinates of C6 by \(\lambda_p\), normalized at \(p_0\) so \(\lambda_{p_0}Z_0=I\) by (10). Explicitly their entries are
\[
 \int_0^\infty\!\langle f,\psi\rangle\,dt
   +\langle a_2h_1+a_1h_0,\psi(0)\rangle
   -\langle a_2 h_0,\partial_t\psi(0)\rangle .                        \tag{16}
\]
Continuity at order 6 on \(Y^6_\beta\) gives \(\|(\lambda_pZ)^{-1}\|\le2\) on a small low neighborhood. Use \([Lv]=(Lv,0,0)\).

#### Lemma G5. A priori estimate on the final weight

For every smooth solution of (13) with \(v\in X^\infty_\alpha\), assuming \(|p-p_0|+A_{70}+B_{70}\) sufficiently small,
\[
 |c|+|v|_{70,-\beta}+|v|_{68,\beta}+|v|_{66,\alpha}
     \le C\|a\|_{70,\alpha}.                                        \tag{17}
\]
The constants are independent of the time support of the arrays.

**Proof.** Whenever \(r'-r\le\alpha\), the product estimate for \(l\ge64\) is
\[
 |Lv|_{l,r'}\le C_l
    ( A_{64}|v|_{l+2,r}+A_l|v|_{66,r} ).                            \tag{18}
\]
In fact the additional multiplier is \(e^{(r'-r-\alpha)t}\), bounded with its derivatives at the three fixed weights. All equalities of weights are allowed. Since \(P_pv\) has effective data \(a-Zc-[Lv]\), the necessary part of C7 gives \(\lambda_p(a-Zc-[Lv])=0\). Apply (18) at \(l=64\) from \(-\beta\) to \(\beta\). The uniform finite matrix inverse gives
\[
 |c|\le C(\|a\|_{64,\alpha}+A_{64}|v|_{66,-\beta}).
\]
C7 at \(-\beta\) also gives
\[
 |v|_{64,-\beta}
 \le C(\|a\|_{64,\alpha}+|c|+A_{64}|v|_{66,-\beta}).
\]
Here we used \(v\in X^\infty_\alpha\) to suppress all poles above the growing line, regardless of which poles have positive imaginary part. Apply (15) at \(n=70\) to the actual data \(a-Zc\). On the fixed low ball the result after substitution is
\[
 |v|_{70,-\beta}\le C(\|a\|_{70,\alpha}+A_{64}|v|_{70,-\beta}).
\]
Choose the low ball once to absorb, then bound \(c\). The constants of (15) are bounded on an initial low ball chosen before this absorption. Apply C7 to the same effective data at \(\beta\) and order 68, and then at \(\alpha\) and order 66, each time using (18) from the preceding line. This proves (17). In particular there is no need to evaluate a row on an arbitrary growing solution. \(\square\)

#### Lemma G6. Existence without solving a derivative-losing fixed point equation

Equation (13) has a unique smooth solution on the final weighted scale for smooth arrays and data in the indicated low neighborhood.

**Proof.** First replace \(L\) by \(L_T=\vartheta(t-T)L\), where \(0\le\vartheta\le1\) is smooth, equals one through zero and vanishes from one onwards, \(T\ge3\). The fixed cutoff is bounded uniformly in every array norm with order-dependent constants. Reduce the order-70 neighborhood by its order-70 multiplier bound. Leave \(Z\) unchanged. For each trial \(c\), solve the ordinary forward equation with data \(a-Zc\) and operator \(P_p+L_T\), calling its solution \(v_T(c)\). It is smooth on all finite slabs by §3. Its effective stationary data are
\[
              a-Zc-[L_T v_T(c)]\in Y^\infty_\alpha .
\]
This membership uses only the compact time support of \(L_T\) and finite-slab existence. Hence \(\lambda_p\) applied to these data is an affine map into a real space of dimension \(k=\dim\mathscr F\). By C7 its zero set is exactly the set of controls for which \(v_T(c)\in X^\infty_\alpha\), because the contours used for \(\lambda_p\) contain all poles above the bottom line. In the homogeneous case \(a=0\), G5 makes this map injective. The linear part is independent of \(a\), so finite-dimensional bijectivity gives a unique zero for arbitrary \(a\). This argument allows the uncontrolled solution and the finite matrix of this **truncated** problem to have very large entries.

For the resulting solution (17) holds uniformly in \(T\). To obtain uniform high bounds let \(n\ge70\) be an integer and put
\[
 H_n=\|a\|_{n,\alpha}+(1+A_n+B_n)\|a\|_{70,\alpha}.
\]
The data \(a-Zc\) are bounded by \(C_n H_n\) at order \(n\) and by \(C\|a\|_{70,\alpha}\) at 64. By (15) and (17) we get \(|v_T|_{n,-\beta}\le C_n H_n\). Apply (18) and C7 to the effective data at orders \(n-2,n-4\), respectively. The high coefficient in (18) is multiplied first by the order-66 norm on \(-\beta\), then by the order-66 norm on \(\beta\), both bounded by (17). Thus
\[
      |v_T|_{n,-\beta}+|v_T|_{n-2,\beta}
                +|v_T|_{n-4,\alpha}\le C_nH_n .                     \tag{19}
\]
All stationary rows vanish at these applications because the very same finite control gave a solution on the smooth final scale. No smallness at orders above 70 was imposed.

Take \(T\to\infty\) along a subsequence on which the controls converge. On any fixed compact time slab the coefficients eventually agree with the exact ones. By the finite-slab Cauchy estimate, the solutions converge there at every order to the solution for the limiting control. Alternatively each fixed weighted order in (19) has weakly compact bounded balls, and local convergence uniquely identifies every weak limit. The limit therefore lies in \(X^\infty_\alpha\), satisfies the exact equation and (17), (19), and is unique by (17) applied to the difference. Linearity follows by uniqueness. \(\square\)

### 7.3. Loss arithmetic and the magnetic row

There are two changes of weight in (19). Set
\[
 b_*=64,\qquad J=2,\qquad n_*=b_*+2J+2=70,\quad
 d=n_*+2=72 .                                                       \tag{20}
\]
The \(J\) here counts weight changes and is unrelated to the damping integer \(N\). The weak line in (15) works for any prescribed \(\beta>0\). Making it small changes the symmetrizer, the tail cutoff times and the size of the low ball. None of those changes increases \(J\). In particular the distance from the unrestricted energy line \(r_{\rm in}\) to the final line plays no role in the derivative count.

For a full target \(y=(a_{\rm wave},y_m)\), take \(\pi_m=y_m\) and \(a=a_{\rm wave}-Z^m_x y_m\). The scalar trace equation is then solved. At order \(n\) the substituted datum costs at most
\[
 \|a_{\rm wave}\|_{n,\alpha}+C_n(1+|x|_{n+2})|y_m| .                \tag{21}
\]
At 70 the extra cost is \(C|y_m|\). Combine (12), (17), (19) and (21) with \(n=\lceil s\rceil+4\). Then \(n+2\le s+7\) and \(n_*+2=d\). On \(|x|_d<\epsilon_0\) the resulting linear right inverse \(S_x\) has image in the fixed splitting
\(\mathscr E=X^\infty_\alpha\oplus\mathscr F\oplus\mathbb R_m\), with
\[
 \boxed{\quad
 |(S_xy)_{\rm fin}|\le C\|y\|_{d},\qquad
 |S_xy|_s\le C_s\left(\|y\|_{s+d}+(1+|x|_{s+d})\|y\|_d\right),
 \quad s\ge d .\quad}                                               \tag{22}
\]
The margins in this choice include the spare derivatives in both traces and in (18). The estimate is for smooth weighted points and data. We make no assertion of smooth output at a finitely regular coefficient point.

## 8. Variation of the inverse

On the entire smooth neighborhood, \(\mathcal M_x S_x=I\) and \(S_x\mathcal M_x|_{\mathscr E}=I_{\mathscr E}\). Thus on smooth data
\[
 S_{x'}-S_x=-S_{x'}(\mathcal M_{x'}-\mathcal M_x)S_x,\qquad
 D S_x[k]=-S_x(D\mathcal M_x[k])S_x.                               \tag{23}
\]
The first formula follows by applying \(S_{x'}\) to the difference equation, using the common image space. It proves joint continuity by (12), (22) at successively higher but finite orders. Dividing by the increment on a line and using this continuity proves the second. Repetition and the product rule give all continuous directional derivatives. In particular these identities include the change of stationary operator, the perturbation, and every component of every column. They never differentiate through a labeling of individual poles.

Here is explicit tame accounting on the same small ball. For a first difference let \(s'=s+2d+2\). On a convex subball, (12), (22), (23) give
\[
 |(S_{x'}-S_x)y|_s\le C_s\left[
 |x'-x|_d\|y\|_{s'}+
 \big(|x'-x|_{s'}+(1+|x|_{s'}+|x'|_{s'})|x'-x|_d\big)\|y\|_d\right].
                                                                    \tag{24}
\]
To justify the separation of high factors, expand the estimates, using the integral of \(D\mathcal M\) on the segment. In each product of seminorms, replace lower indices by \(d\) if needed. Count the sum of indices in excess of \(d\). A call to an inverse at order \(l\) uses at most \(l-d+d\) excess at its inputs by (22). A differentiated operator uses at most \(l-d+2\) by (12). All its other inputs are low. Thus the sum at the leaves is at most \(s-d+2d+2\). Interpolate each norm between \(d\) and \(s'\). The high exponents sum to at most one. Weighted arithmetic–geometric mean bounds the product by terms with at most one high norm, and all remaining base-point norms are bounded on the low ball. This proves (24), including when a low norm is zero by continuity.

For \(j\) derivatives the same counting has at most \(j+1\) inverse factors and \(j\) differentiated operators. One can use \(s'=s+(j+1)d+2j\) with all variation directions and the datum low except at most one high factor, or a high base point times all low factors. This proves smooth tameness on the smooth scale. In particular the variation is controlled at nonsolutions, with a fixed loss for each derivative independent of the requested Sobolev order. There is no infinite series of compositions of a derivative-losing operator.

## 9. Solving by tame submersion

For comparison, the regularity ledger of [Hintz–Vasy, Theorem 11.1, pp.129–130](https://arxiv.org/pdf/1606.04014#page=129) is \(D_{\rm NM}=16d^2+43d+24\). We keep this conservative bound and use the direct proof in Lemma N.1. Work in the fixed splitting \(\mathscr E\). Use \(X^s_\alpha\) with the finite parameters as source scale and \(Y^s_\alpha\oplus\mathbb R\) as target scale. Suppose \(d=72\), the map \(\Phi\) is as in (9) with (12), (22), and \(y\) is smooth with
\[
 D_{\rm NM}=16d^2+43d+24=86064,\qquad
 \|y\|_{D_{\rm NM}}<1,\qquad \|y\|_{2d}<\epsilon_1 .
\]
Then \(\Phi(x)=y\) has a smooth solution in the chart for sufficiently small \(\epsilon_1\) independent of the higher norms of \(y\).

Denote source smoothing by \(J_\theta\) to distinguish it from the right inverse. Conjugate by \(e^{\alpha t}\), extend at each finite face by a common smooth Sobolev extension bounded at each order (in corner charts extend successively across the two half-spaces), cut off Fourier variables at frequency \(\theta>1\) with a smooth cutoff equal to one near zero, restrict and undo the weight. Use localized frames with partition and auxiliary cutoffs equal to one on the first supports, and identity on the finite coordinates. For \(s\ge r\) the resulting estimates are
\[
 |J_\theta z|_s\le C_{s,r}\theta^{s-r}|z|_r,\qquad
 |(I-J_\theta)z|_r\le C_{s,r}\theta^{r-s}|z|_s .
\]
They follow by bounding \(\langle\xi\rangle^{s-r}\) on the support of the cutoff and its reciprocal on the support of the complement. Patching the identity gives the error estimate. The interpolation inequality on either scale follows from Hölder on the Fourier side after extension and restriction, with a constant depending only on the orders.

Let \(\varphi=\Phi-y\) on a small ball of radius \(r_*>0\) in order \(3d\). By (12), it is \(C^2\) there on smooth points and
\[
 \|\varphi(x)\|_s\le C_s(1+\|y\|_s+|x|_{s+d}),\qquad
 \|D^j\varphi(x)[v_1,\ldots,v_j]\|_{2d}
       \le C\prod_i|v_i|_{3d}\quad (j=1,2),                           \tag{25}
\]
using \(2d+2\le3d\). The weaker \(s+d\) on the right follows from \(s+2\) in (12) by monotonicity of the norms. The first inequality is for every \(s\ge d\). These inequalities and (22) are precisely the inputs used in Lemma N.1. That proof works for arbitrary smooth targets \(y\) satisfying the same bounds, since only their norms, the initial residual \(-y\), and the derivatives of \(\Phi\) enter.

Only \(y=y_{\mathfrak d}\) from the geometric data is used below. Both required inequalities hold by §4 for sufficiently small \(H^{86068}\) differences in all spatial components of smooth constrained data. The argument gives local surjectivity for general smooth targets as well. The chart and ball can be made arbitrarily small at the fixed low order by reducing the neighborhood of data. This sufficient order is deliberately generous. No optimal threshold or uniqueness of redundant nonlinear gauges is asserted. The iteration below itself needs a bound below one on the target at \(65d\) and smallness at \(2d\), hence a bound at spatial order \(4684\) and smallness at \(2d+4\) with constants depending on the jet map.

## Lemma N.1. Convergence using the stated finite smallness

We give a proof of the submersion step used in §9, so the precise version of an abstract iteration theorem is immaterial. We use its smoothing estimates, (22) and (25), including their validity **off** the zero set. Write \(J_\theta\) for source smoothing and \(F=\Phi-y_{\mathfrak d}\) for the residual. This proof works on the fixed splitting, with identity smoothing on its finite-dimensional coordinates. Constants in all estimates up to order \(65d\) can be fixed independently of the datum if \(\|y_{\mathfrak d}\|_{D_{\rm NM}}<1\), since \(65d=4680\le D_{\rm NM}\). We retain the sufficient data condition of §9 and claim no sharpness for it.

**Proof.** Start at \(x_0=0\) and choose \(\theta_0\ge 2\), \(\theta_{j+1}=\theta_j^{3/2}\). As long as we remain in the \(3d\) ball write
\[
 f_j=F(x_j),\qquad v_j=-S_{x_j}f_j,\qquad
 h_j=J_{\theta_j} v_j,\qquad x_{j+1}=x_j+h_j .
\]
Each point is smooth after finitely many steps. Let \(e_j=\|f_j\|_{2d}\). Equation (22) at \(s=d\) gives \(|v_j|_d\le C e_j\) because \(|x_j|_{2d}\) stays bounded. Hence
\[
 |h_j|_s\le C_s\theta_j^{s-d}e_j\quad (s\ge d).
 \tag{N1}
\]
Assume up to and including the present step that \(e_i\le\theta_i^{-10d}\) and all previous segments were in the ball. Since \(\theta_{i+1}/\theta_i\ge\sqrt2\), the sum of (N1) at \(3d\) through the current step is bounded by \(C'\theta_0^{-8d}\). Choose the starting scale large enough that this lies inside half the ball. Thus the current whole segment stays inside too.

For any fixed \(s>d\), summing (N1) only over \(i<j\), even with \(e_i\le1\), gives
\[
 |x_j|_s\le C_s\theta_j^{2(s-d)/3}.
\]
This estimate includes \(j=0\) since the sum is empty. The geometric-series bound is uniform in the starting scale. Applying first (22), then (25) at \(s+d\), and the last bound at \(s+2d\), yields
\[
 |v_j|_s\le C_s(1+\|y_{\mathfrak d}\|_{s+d})\theta_j^{2(s+d)/3}.
\]
For \(s\ge3d\) the smoothing error at \(3d\) is therefore bounded by
\(C_s(1+\|y_{\mathfrak d}\|_{s+d})\theta_j^{(11d-s)/3}\).
The cancellation \(DF(x_j)v_j=-f_j\) is exact. Taylor's integral formula along the segment, with the two derivative bounds in (25), now gives
\[
 e_{j+1}\le C_s(1+\|y_{\mathfrak d}\|_{s+d})\theta_j^{(11d-s)/3}
               + C\theta_j^{4d}e_j^2.                               \tag{N2}
\]
At \(s=64d\) the two powers are at most \(-53d/3\) and \(-16d\), strictly below \(-15d\). Enlarging \(\theta_0\) once using just the uniform constants gives \(e_{j+1}\le\theta_{j+1}^{-10d}\). Now fix that \(\theta_0\) and impose \(\|y_{\mathfrak d}\|_{2d}\le\theta_0^{-10d}\). This starts and completes the induction.

To obtain smooth convergence, keep this one sequence. Whenever \(e_j\le C_b\theta_j^{-b}\) with \(b\ge10d\), choose any integer \(s\ge 6b-d\). Both exponents in (N2) are at most \(4d-2b\), so the bound holds with
\[
 b'=\tfrac43 b-\tfrac83 d,\qquad b'-8d=\tfrac43(b-8d).
\]
The new constant may depend on the high norm of this particular smooth datum, and can absorb \(j=0\). No previous restriction is changed. Iteration makes \(b\) arbitrarily large. For each fixed order \(s\ge d\), (N1) is then summable at that order. Completeness and nesting give a common smooth limit in the ball. Continuity of \(F\) and \(e_j\to0\) give the required zero. \(\square\)

## 10. Subsidiary equations, forward domain and limit

Only now take a zero of (9) with constrained geometric data. All quantities below use this solved \(g,F\). For any two-form,
\[
 \nabla^a\mathcal T_{ab}
   =F_b{}^c J_c+\tfrac12 F^{ac}(dF)_{abc}.
\]
This follows by expanding the divergence, using antisymmetry to combine the two derivatives of \(F\) other than the current, and differentiating its norm. The trace of \(\mathcal T\) is zero in dimension four. Also \(\nabla^b J_b=0\) by commuting the two coordinate derivatives of the antisymmetric tensor density \(\sqrt{|\det g|}F^{ab}\). The contracted Bianchi identity, constant \(\Lambda\) and (4) therefore give
\[
 \mathfrak B_{g,F}(2\mathcal R,-J)=0,\qquad
 \mathfrak B_{g,F}(U,V')=
       (\operatorname{div}_g G_g U-4F_b{}^c V'_c,\ \operatorname{div}_g V').
\]
Apply this to (6) at the zero, obtaining \(\mathfrak B_{g,F}D_{g,p}(c_g,l_g)=0\). In detail, with \(\square=\nabla^a\nabla_a\),
\[
 \begin{aligned}
 \square l_g-\mu_p\operatorname{div}(v l_g)&=0,\\
 (\square+\operatorname{Ric}^{\sharp})c_g-2\lambda_p\operatorname{div}Z(c_g)
      &=4F_b{}^c(dl_g-\mu_p v l_g)_c .
 \end{aligned} \tag{26}
\]
Here \(G_g^2=1\) and \(2\operatorname{div}G_g\nabla_{(a}c_{b)}
=(\square+\operatorname{Ric}^\sharp)c\). No derivative of the finite source is discarded. It is included in the unknown violations themselves. All coefficients in this triangular, homogeneous system are now fixed.

By §4 and the scalar and trace rows, \(c_g=l_g=0\) initially and \((G_g\mathcal R)(n,\cdot)=J(n)=0\). The latter Maxwell equality is the electric Gauss law. In a unit normal frame tangential derivatives of each zero restriction vanish and the algebraic damping terms vanish. Hence
\[
 (G_gD_1(c_g,l_g))(n,\cdot)=-\nabla_n c_g,\qquad
 D_2(c_g,l_g)(n)=-\partial_n l_g .
\]
For example \(D_{1,nn}=-2\nabla_n c_{g,n}\) and its trace is \(2\nabla_n c_{g,n}\), giving the required single minus sign after trace reversal. The normal rows of (6) now give zero derivative traces. Cauchy uniqueness for the scalar equation in (26), then the one-form equation, on every finite slab gives \(l_g=c_g=0\). Thus \(\mathcal R=J=0\) and \(dF=0\). This last argument requires uniqueness for the subsidiary IVP. The spectral damping used in the center pairing is a separate, stronger input.

The solution is defined for all \(t\ge0\) on the fixed extended product by the smooth weighted construction. Uniform time orientation and both future exits were checked in §3. Every past-directed causal curve in its interior can be continued back to the initial slice unless already there. Indeed on a compact time slab the temporal covector bounds causal spatial speed in the time parametrization, the outer faces cannot be reached in the past from the interior by strict outflow, and a finite limiting time has a spatial limit allowing continuation. This is the forward development on the stated product, with the usual domain-of-dependence interpretation for a slice with boundary. No incoming horizon or axis data are prescribed. The two horizon collars are ordinary regions of the evolution. Scalar and tensor norms in polar disk charts give smooth full caps. We make no assertion about the interior beyond the exits, nor that the two original coordinate cylinders remain the exact null horizons of the perturbed solution.

For \(t\ge2\) equation (4) gives the claimed remainder exactly. Sobolev embedding on translated bounded slabs at arbitrarily high orders implies convergence in every fixed regular \(C^k\) norm at rate \(O(e^{-\alpha t})\), paying one derivative for \(du\). The Hodge map converges with the metric. Stokes on the product and the now source-free Maxwell equations give constant integrals of \(F\) and \(*_g F\) on all homologous spheres. Comparing (8) with (3) at infinity yields
\[
            m=m_{\mathfrak d},\quad e=e_{\mathfrak d},\qquad
            (Q,P)= (1+Ha^2)(e_{\mathfrak d},m_{\mathfrak d}).         \tag{27}
\]
Thus the two remaining physical parameters at fixed flux are \(M,a\). The charges can vary with the data, including pure electric and pure magnetic centers. The construction used \(e\) for the full off-shell range of the wave differential.

**Geometric interpretation.** Exact one-form changes do not change \(F\). Diffeomorphisms act on the two fields together. The magnetic class is preserved under smooth orientation and sphere-class preserving reidentifications, and a change of its representative by an exact form is absorbed in the reduced potential. Tilts of the aligned nonzero spin are changes of angular identification. Here is a nonlinear check of the remaining readout. Use the intrinsic complex scalar
\[
 \mathcal S=(-F_{ab}F^{ab}+iF_{ab}(*F)^{ab})/2,\qquad
 R_s-iP_s=\left((e+i m)^2/\mathcal S\right)^{1/4}.
\]
On (3), \(\mathcal S=((Q+iP)/(r-iaz)^2)^2\) by the two orthogonal area forms in §2. The charge is nonzero and \(4\arctan(|a|/r)<\pi\) uniformly with collar slack. Thus the principal fourth root works on the whole late end, independently of charge angle, and on a member gives \((r-iaz)/\sqrt{\Xi}\). Consequently the scalar
\[
 (R_s^2+P_s^2)|dR_s|_g^2+H R_s^4-|e+i m|^2
\]
differs by a uniformly vanishing error from
\[
        p_{a,M}(R_s)=\frac{1-Ha^2}{\Xi}R_s^2
                  -\frac{2M}{\Xi^{3/2}}R_s+\frac{a^2}{\Xi^2}.
\]
Indeed on the member use \(g_p^{-1}(dr,dr)=\Delta/R\), and then use smooth convergence. Under any smooth orientation and sphere-class preserving simultaneous comparison taking the future end to the future end, the fluxes agree, and the two polynomial defects tend to zero on corresponding points. Vary an interior radius over an interval in the first chart and send \(t\) to infinity. The polynomials agree on that interval of limiting \(R_s\). Their quadratic coefficients fix positive \(a\), their linear coefficients fix \(M\), and (27) fixes the numerators. This comparison needs neither a limit of a gauge generator nor uniqueness of the gauge coefficients. It concerns representations of the same end.

Finally the reference block times the charge circle is compact. All constructions are local with open physical parameter neighborhoods, so use finitely many smaller patches and, in the chosen time convention, the minimum of their positive solution rates and maximum of their finite losses. For rates expressed in each reference's event units include the bounded positive time conversion on each patch, or take half the minimum after shrinking to time ratios in \((1/2,2)\). This weakens the **conclusion for solutions** only. The inverse on each patch always used its own full wave weight. The proof gives no numerical lower bound for the bounded-frequency gap.

# The final axis identification

## Lemma A.1. A relative diffeomorphism fixing the data

Use the oriented unit sphere of the regular product, and identify the reference north direction with \(e_3\). In the aligned chart the limiting family has spin \(a e_3\) with \(a>0\). In a presentation in which its direction is a nearby unit vector \(n\), write
\[
 v=e_3\times n,\qquad Jx=v\times x,\qquad
 R_n=I+J+J^2/(1+e_3\cdot n).
\]
Then \(R_n e_3=n\), \(R_n\in SO(3)\). Indeed \(J^t=-J\), \(J^3=-|v|^2J\), and \(|v|^2=1-(e_3\cdot n)^2\) give orthogonality by multiplication and the image of \(e_3\) by the triple product. Continuity from \(n=e_3\) gives determinant one. Set
\[
 n_t=\frac{(1-\chi(t))e_3+\chi(t)n}{|(1-\chi(t))e_3+\chi(t)n|},
 \qquad \mathcal D_n(t,y,\omega)=(t,y,R_{n_t}\omega).
\]
The denominator is positive for \(n\ne-e_3\). The inverse uses \(R_{n_t}^t\) on each fiber. This is a smooth diffeomorphism, the identity through time one, preserving both radial exits. After time two its pullback sends the tilted representative \((R_n^{-1})^*(g_p,F_p)\) to \((g_p,F_p)\), where rotations in this formula act only on the sphere. Equivalently pull back the aligned solution by \(\mathcal D_n^{-1}\) to express it in the tilted convention. This operation is applied **after** the geometric evolution. It need not preserve the hyperbolic gauge on the ramp. The decay estimate persists since the final rotation is constant and the ramp is compact. In the aligned solution itself take \(n=e_3\). No direction is inferred from a choice of gauge coefficients.

An infinitesimal tilt \(\dot n\perp e_3\) has generator \(\chi(t)(e_3\times\dot n)\times\omega\), up to inversion of the comparison. The field-strength variation is its Lie derivative on the same pair. Each rotation preserves the slice area and the sphere homology class. On the spacetime ramp the pullback of the fixed area form may acquire mixed time components. Its difference from that form is exact by integrating Cartan's identity along the isotopy obtained by replacing \(\chi\) by \(s\chi\), \(0\le s\le1\). This supplies the compensating global one-form for the magnetic representative. \(\square\)

# Joining the arguments

## Lemma J.1. The input to the nonlinear argument

Assume the results of the damping, stationary, radiation and optical chapters as proved there. Then the center hypothesis of §1 holds on the full wave space for every reference in the box.

**Proof.** Time normalization at the center preserves the sign of the imaginary frequency. An angular rotation of a stationary chart translates each azimuthal frequency by a real constant. The radial changes of chart in the exterior are handled by the future germs in R.5 and S.6. In particular there is no condition of smoothness in a singular Boyer–Lindquist chart. By F5 and C3 the generalized states are smooth polynomial modes. At the stationary solution the identity \(\mathfrak B E=0\) follows by differentiation of the Bianchi and divergence identities in §10, because the two background residuals vanish. Apply it to \(P=E+DC\). The coefficients of \(C\) commute with stationary time differentiation, so D gives \(Cu=0\) for the entire chain. Projection to \((k,df)\) now gives a linearized Einstein–Maxwell solution of the same or lower time degree.

Apply R to each azimuthal projection and to the conjugate systems. A vanishing sequence of Fourier coefficients implies vanishing of the smooth radiative tensor in the regular frames by completeness of the circle characters. The two optical directions thus satisfy K. The magnetic component of the projected variation has integral zero since \(df\) is exact. The readout of P.3 kills simultaneous Lie derivatives and distinguishes the four parameter columns. It follows that just the three fixed-magnetic-flux directions remain, and these occur only at zero frequency. P.4 gives the global lift, including the possible extra degree at zero. Surjectivity onto the three coordinates uses the forward generator correction and the expansion of the resulting wave solution in P.4. This direction of the proof does not assume surjectivity of the nonlinear differential. The real structure is preserved by all physical equations, and symmetrizing the lifts gives the real assertion. This proves precisely the hypothesis of §1. \(\square\)

## Lemma J.2. A uniform gap modulo gauge

With the same inputs there exists \(\epsilon>0\), common to the closed block and all charge angles in event units, such that in \(\Im\sigma\ge-\epsilon\) the following statements hold.

* At every nonzero frequency the entire generalized mode space of \(P\) is the gauge image of the mode space of \(L=C\mathcal G\) at that frequency.
* At zero the quotient by this image has dimension three, with no nontrivial Jordan action on the quotient. For the ungauged metric and field strength modulo infinitesimal diffeomorphisms the corresponding dimensions are zero and four.
* At every frequency in this region \(n_P=n_L=n_Y+n_0\) in the notation of V1. By decreasing \(\epsilon\) we may take \(n_0=1\) at zero and zero elsewhere. These identities permit residual gauge poles arbitrarily close to the real axis as the background varies.

**Proof.** Denote the wave and generator generalized mode spaces at a single frequency by \(U_\sigma,V_\sigma\). On polynomial modes \(\mathcal G\) commutes with the stationary time derivative and \(P\mathcal G=DL\). Thus \(\mathcal G V_\sigma\subset U_\sigma\) at every frequency. By K.2b and V1 its kernel has dimension three at zero and vanishes at all other frequencies. In particular
\[
  \dim(U_\sigma/\mathcal G V_\sigma)=n_P(\sigma)-n_L(\sigma)+3\,{\bf1}_{\sigma=0}.
\]
V1 proves the triangular count in the Fredholm band by the same graph argument as in the upper half-plane. P.4 and J.1 give \(n_P=n_L\) on and above the real axis, at **every** point of the block. Crucially, away from zero the difference \(n_P-n_L\) is nonnegative, independently of any stability assertion below the real axis.

At one center choose a pole-free line \(\Im\sigma=-\rho\) by C7, taking \(\rho\) small enough for all four pencils \(P,L,Y,0\) and strictly less than the subsidiary depth. Require that only nondecaying poles lie above the line at this center. The diagonal estimates in V1 and triangular inversion suffice for \(L\). The compact rectangle for all poles above the line can be chosen locally uniformly by the order-six energy bound and (H). At the center the total counts above the line agree for \(P\) and \(L\). They continue to agree on a neighborhood by C5–C7 applied separately to each pencil. At every nearby member in the block the difference at zero is still zero by J.1. Thus the sum of the nonnegative differences at all other frequencies is zero, so each vanishes separately. The scalar count above the line persists as one, already exhausted by constants by V2. The quotient at zero has stationary representatives modulo gauge by P.4. This proves the claimed relations on the patch. Compactness gives a finite subcover. Take half the minimum of the depths in common units, shrinking also for the bounded time conversions. This step gives no computed value for \(\epsilon\).

For completeness consider any smooth exponential polynomial solution of the ungauged linearized system, with frequency in the stated region. The magnetic period is constant in time by closedness. It vanishes unless the frequency is zero, at which point we subtract the corresponding stationary magnetic variation. The remaining closed two-form \(f=dt\wedge b(t)+c(t)\) has exact spatial restriction since \(X\) retracts onto a sphere. A primitive of the same frequency and polynomial type can be chosen as follows. In \(f\) remove the exponential factor from the coefficients. For each polynomial coefficient of the spatial two-form choose a smooth primitive on \(X\), using its vanishing period. Restore the time factors to obtain a spatial one-form \(u\). Since \(\partial_t c=d_X b\), \(\partial_t u-b\) is closed in space. Its polynomial coefficients have smooth primitives by \(H^1(X)=0\), yielding a function \(v\) with \(d_Xv=\partial_t u-b\). Then \(d(u+v\,dt)=f\).

Let \(w\) be the metric variation paired with this potential. Solve \(L\xi=-Cw\) within exponential polynomials, allowing a higher degree. Indeed express the right side as the residue at \(\zeta=\sigma\) of \(e^{-it\zeta}b(\zeta)\) for a finite sum of negative powers with smooth spatial coefficients. The power \((\zeta-\sigma)^{-j-1}\) produces \((-it)^j/j!\). Take the same residue with \(b\) replaced by \(\widehat L(\zeta)^{-1}b\). The inverse is meromorphic with only a finite principal part and preserves smoothness of these coefficients by consistency across Sobolev orders. Multiplying back under the integral proves the equation even at a pole. Now \(w+\mathcal G\xi\) is in \(U_\sigma\). Two such lifts at the same frequency of gauge-equivalent field-strength perturbations differ by a gauge with polynomial generator after the adjustment in P.4, and the difference of the gauge conditions puts this generator in \(V_\sigma\). Conversely, every element of \(U_\sigma\) satisfies \(Cw=0\) by D in this band, so it projects to an ungauged solution. This identifies the quotient for zero magnetic variation. The magnetic class adds one stationary direction at zero, independent by its period. \(\square\)

## Conclusion of the proposed theorem

The lifted modes in J.1 yield the compactly supported columns (10). C6 and C7 keep the obstruction matrix invertible on a neighborhood after the finite splitting. The magnetic scalar row supplies the fourth parameter without treating a change of magnetic class as a global exact two-form. G1–G6 and §§7–8 produce the inverse with \(d=72\) on this neighborhood, including at the nonsolutions used in N.1. Sections 4 and 9 verify its data bounds. Applying N.1 gives a zero of the reduced problem. Section 10 propagates both gauge conditions by finite-time uniqueness and identifies the fluxes of the limit. A.1 specifies the comparison at the final axis. Compactness supplies a common positive decay rate for solutions in the sense of §10.

Only the number of columns at a chosen center is used here, through a basis of a finite-dimensional Laurent space. Its actual dimension and a numerical depth for a full wave contour are separate spectral questions. The sign and size of the subsidiary strip cannot answer them. In particular none of the seven numerical frequencies in B.2 serves as a bound for the full resolvent.

## References and scope of dependencies

**Charged and rotating backgrounds.** P. Hintz, [Non-linear stability of the Kerr–Newman–de Sitter family of charged black holes](https://arxiv.org/abs/1612.04489), supplies the slow-rotation comparison and the framework for treating the two charges. The conformal Killing–Yano tensors of the larger exact family are discussed by D. Kubizňák and P. Krtouš in [On conformal Killing–Yano tensors for Plebański–Demiański family of solutions](https://arxiv.org/abs/0707.0409). K.2–K.7b work directly with first variations.

**Stationary and nonlinear estimates.** Related arguments are in A. Vasy with an appendix by S. Dyatlov, [Microlocal analysis of asymptotically hyperbolic and Kerr–de Sitter spaces](https://arxiv.org/abs/1012.4391), and S. Dyatlov, [Spectral gaps for normally hyperbolic trapping](https://arxiv.org/abs/1403.6401). For wave propagation, normal operators and tame estimates see P. Hintz and A. Vasy, [Semilinear wave equations on asymptotically de Sitter, Kerr–de Sitter and Minkowski spacetimes](https://arxiv.org/abs/1306.4705), [Global analysis of quasilinear wave equations on asymptotically Kerr–de Sitter spaces](https://arxiv.org/abs/1404.1348), and [The global non-linear stability of the Kerr–de Sitter family of black holes](https://arxiv.org/abs/1606.04014).

For a second approach to slowly rotating vacuum solutions see A. Fang on [linear](https://arxiv.org/abs/2207.07902) and [nonlinear](https://arxiv.org/abs/2112.07183) stability. A. Davey, O. Dias and D. Sola Gil [study scalar perturbations of the charged rotating family](https://arxiv.org/abs/2404.03724) in connection with strong cosmic censorship.

For comparison at general subextremal Kerr–de Sitter parameters see O. Petersen and A. Vasy, [Wave equations in the Kerr–de Sitter spacetime](https://arxiv.org/abs/2112.01355) and [Stationarity and Fredholm theory in subextremal Kerr–de Sitter spacetimes](https://arxiv.org/abs/2306.09213), and P. Hintz, O. Petersen and A. Vasy, [Conditional non-linear stability of Kerr–de Sitter spacetimes in the full subextremal range](https://arxiv.org/abs/2508.06620). The vacuum statements do not supply a rough estimate for our gauge and bundle. The sign of the transport, the moving graph argument and the fixed growing weight are addressed in T1–T5, F1–C8 and G1–G4.

**Separation.** The relevant papers are P. Hintz on [the coupled Kerr–Newman separation](https://arxiv.org/abs/2609.33661), D. Yoshida on [radiative perturbations with positive cosmological constant](https://arxiv.org/abs/2610.20500), and J.-K. Zhao on [algebraic separation with either cosmological sign](https://arxiv.org/abs/2610.22274). In particular R.1–R.5 use the adapted frame and matrix-separation method. The numerical references are [S. Sarkar et al., Tables II–III](https://arxiv.org/pdf/2611.09606v2#page=24) and [V. Cardoso et al., Table I](https://arxiv.org/pdf/1711.10502#page=8). Only the tabulated values enter the comparisons, which are logically independent of Theorem R.

**Computational supplements.** The primary checks use FLINT with Arb, rational polynomial algebra and paired release and instrumented builds. The source archive includes the coefficient witness, exact identity tests, complete interval programs, independent point checks, archived outputs, a verification driver and Lean source. The program and proof dependencies are described in README.md. Each empirical comparison is labeled separately from interval claims.

## Additional tests and interpretation

The generating expressions and operation trees are documented in README.md. The coefficient specifications, their compiled evaluations and repeated sweeps share a common source. In the south-axis calculation the proven uniform floor is \(0.00272\). A numerical search places the minimum near \(0.00272651\) at \(c=1.01\). The positive terms have scale \(O(\delta)\) in this regime. The negative fixed-weight cost prevents extending the assertion to arbitrarily small widths.

The two-dimensional test described in Appendix A of the journal text uses the four coupled rows in the positive sector at azimuth two before separation. Write \(t=(r-1)/\delta\), \(x=\cos\theta\), \(b=\sqrt{(1+x)/(1-x)}\). After extracting the common radial factor with logarithmic derivative
\[
 (-2+iK(1)/D'(1))/(r-1)-iK(c)/(D'(c)(r-c)),
\]
use \((1-x)^2\) and \(b(1-x)^2\) as angular weights, and the extra radial factor \(t\) on the two vanishing entries. The file checks/unsplit.py specifies the scaled rows in matrix order. Each resolution starts from a pseudorandom unit direction after normalization in the first step, with the same shift. Only the comparison after iteration reads the root. The results are sensitive to rounding at high order.

| Grid order | Complex unknowns | Absolute frequency difference |
|---:|---:|---:|
| 6 | 144 | 1.285e-7 |
| 8 | 256 | 5.222e-10 |
| 10 | 400 | 3.594e-12 |
| 12 | 576 | 7.647e-14 |
| 14 | 784 | 1.795e-13 |
| 16 | 1024 | 4.035e-13 |

This comparison tests the separation using the antecedent radiative system. A numerical zero alone supplies no statement about a smooth metric perturbation.
