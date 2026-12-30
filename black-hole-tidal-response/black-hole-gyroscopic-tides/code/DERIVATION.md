# Three-tide exchange on a future vacuum horizon

## The observable

Set \(G=c=M=1\). Consider three independently labelled tidal variations, each of rank at least two, with the magnetic slot last for EEB. Use
\(E_L=\partial_L\phi,\ B_L=\partial_L b,\ \nabla\times A=2\nabla b\)
for incident potentials. Put \(x=\cos\theta,\ y=i\varphi,\ s=1-x^2\). The analytically continued round metric is \(q=dx^2/s-s\,dy^2\). All pairings below are bilinear, with the real sphere measure divided by \(4\pi\). For each leg write \(Y_i\) for the monic spherical harmonic, \(m_i\) for its \(y\)-weight and \(a_i Y_i\) for the incident scalar \(X_{i,L}n^L/\ell_i!\). Thus \(a_i\) includes the factor \(i(\ell_i+1)/2\) multiplying the growing magnetic one-form amplitude. Here \(X_{i,L}\) denotes E or B. For vector harmonics use instead the operator
\[
 X f=Kdf=(f_y/s,s f_x),\qquad K^2=1,\quad K^\dagger=-K,\qquad
 \{f,g\}=df\cdot Xg=f_xg_y-f_yg_x .
\]
Explicitly, \(Y_{\ell m}=e^{my}s^{|m|/2}P_{\ell m}(x)\), where the polynomial has degree \(\ell-|m|\) and leading coefficient one for either sign of \(m\). These conventions give \(dx\wedge dy=-i\sin\theta\,d\theta\wedge d\varphi\). A unit growing transverse one-form \(r^{\ell+1}XY\) therefore has radial curl \(i\lambda r^{\ell-1}Y\), fixing the phase of \(a_B\).

Raise indices with \(q\). In particular \(\operatorname{curl} Xf=\Delta f\) with curl defined by the \(xy\) component of the exterior derivative.

**Statement.** On the regular, nonextremal, adiabatic branch specified below the normalized sphere integral of the Einstein symplectic current is
\[
 F_{jk}=-48\,\tau T\,\nu_i,\qquad (i,j,k)\ \text{cyclic},\qquad \sum\nu_i=0.
\]
Use \(\nu_i=m_i/4\) for the stationary coefficient of one code spin \(J_z=-i\), and \(\nu_i=-i\omega_i\) for unspun time-dependent tides proportional to \(e^{-i\omega_i v}\). In the second case retain one time derivative and use the time-integrated kernel, or equivalently its zero-total-frequency coefficient. In the first case \(\sum m_i=0\) comes from the sphere average. The dynamic case needs this angular selection too.

Use a right-handed epsilon with one index from each tensor in slot order and contract the rest in \(k_{ij}=(\ell_i+\ell_j-\ell_k-1)/2\) cross pairs. Call this single contraction \(T\). With \(N=\sum\ell_i,\ D=N!!\prod k_{ij}!\),
\[
 \lambda_i=\ell_i(\ell_i+1),\quad L_i=\lambda_i(\lambda_i-2),\quad
 p_i={\ell_i!\over(2\ell_i-1)!!\,\ell_i(\ell_i-1)},\qquad
 \boxed{\tau={2p_1p_2p_3\over3D}
 \begin{cases}
 L_1+L_2-L_3 & EEB,\\
 L_1+L_2+L_3 & BBB .
 \end{cases}}
\]
The domain is an odd total degree and strict triangle inequalities. Outside it the bracket integral below vanishes. No factorial of a negative or fractional index is intended. This excludes an unconditional claim of a nonzero number for every triple of integers. Even inside the domain a chosen \(T\) or spectator weight can vanish. Use labelled variations before identifying equal legs.

The proof concerns the exchange, with fixed background rotation charges on the cuts and leading incident normalizations. [Spin control](SPIN.md) and [the dynamical test](DYNAMIC.md) specify these qualifications. The normalization \(F_{jk}=-4(R_j-R_k)\) when speaking of the exterior matched readings is an additional matching convention. The horizon calculation fixes the current directly.

## 1. Four-dimensional reduction

Take Gaussian null coordinates at the future horizon, with affine transverse coordinate \(h\) increasing outwards. A convenient parametrization to the required normal order is
\[
 ds^2=2\,dv\,dh-2h\kappa\,dv^2-4h\Pi_A\,dv(dx^A-W^A dv)
       +\gamma_{AB}(h)(dx^A-W^A dv)(dx^B-W^B dv)+O(h^2)_{v\mu}.
\]
The \(W\) in this expansion is extended constantly in \(h\). On the cut \(l=\partial_v+W\), \(\nabla_l l=\kappa l\), and \(\Gamma^v_{Al}=\Pi_A\). Choose conformal sphere coordinates at each time, \(\gamma(0)=4\mathcal A q,\ \mathcal A=e^C\). Choose a normal frame with the static gradient part of \(\Pi\) removed, so \(\Pi=X\chi\) to zeroth derivative order and \(\mathcal F=\Delta\chi\). A static exact part can be removed by a cut displacement since the unperturbed surface gravity is nonzero. Hold the residual conformal frame, center, charges and incident data fixed in variations.

Let \(\epsilon\) count a slow derivative or a first spin. Expansion and shear are given by the trace and trace-free parts of \(B=\tfrac12(\partial_v+\mathcal L_W)\gamma\). The vacuum \(ll\) equation is
\(l\theta=\kappa\theta-\theta^2/2-\sigma^2\).
On the slow future branch the exponentially growing homogeneous solution is absent. Thus \(\theta=O(\epsilon^2)\). With \(w=\mathcal A W^\flat_q\), and \(S(w)_{AB}=D_{\langle A}w_{B\rangle}\), this gives
\[
 D\cdot w=-\dot{\mathcal A},\qquad
 \sigma=4\Sigma,\qquad \Sigma=S(w)-(dC\otimes w)^{\rm STF}.
\]
Here and below \(D\) with indices is the round connection. The null Codazzi equation \(R_{lA}=0\) gives
\((\partial_v+\mathcal L_W)\Pi+\operatorname{div}_\gamma\sigma-d\kappa=0\)
at this order. The divergence of a trace-free covariant two-tensor in two dimensions scales by the inverse conformal factor. Cartan's identity gives \(\mathcal L_W\Pi=d(\Pi\cdot W)+\iota_W d\Pi\). Consequently
\[
 D^B\Sigma_{AB}+\mathcal F(Kw)_A+\mathcal A\dot\Pi_A
       =\mathcal A D_A k,\qquad k=\kappa-\Pi\cdot W.                 \tag{1}
\]
This derivation uses the vacuum null constraint underlying [Damour's equation](https://arxiv.org/abs/gr-qc/0508003). In stationary coordinates \(w=X\psi\) by the absence of harmonic one-forms, and (1) is precisely the proposed forced Stokes equation. In time-dependent coordinates it also has a longitudinal velocity and a time derivative of the normal connection.

For the gravitational surface potential strip \(1/(16\pi G)\), and choose
\(\Theta^h=\sqrt{|g|}(g^{ab}\delta\Gamma^h_{ab}-g^{ha}\delta\Gamma^b_{ab})\).
At \(h=0\), \(g^{h\mu}=l^\mu\), \(\Gamma^h_{AB}=-B_{AB}\), \(\Gamma^h_{hA}=-\Pi_A\), \(\Gamma^h_{hv}=-\kappa+\Pi\cdot W\). Direct contraction yields
\[
 {\Theta^h\over\sqrt{\gamma}}=
 -2\delta\kappa+2\Pi_A\delta W^A-\delta\theta
 -B^{AB}\delta\gamma_{AB}-l(\delta\log\sqrt{\gamma}) .
\]
The metric variation is conformal, the trace terms start at two derivatives and the last term is a cut divergence and a time cap up to expansion. The cap vanishes for stationary variations or in the zero-total-frequency integral. Dropping exact **field-space variations** and using \(\sqrt\gamma=4\mathcal A\sqrt q\) leaves
\[
 \Theta=8\langle k\,\delta\mathcal A-w\cdot\delta\Pi\rangle
       =8\langle k\,\delta\mathcal A-\psi\,\delta\mathcal F\rangle,
 \qquad w=dU+X\psi .                                             \tag{2}
\]
The second equality uses \(\langle X\psi\cdot X\delta\chi\rangle=\langle\psi\Delta\delta\chi\rangle\). Thus
\[
 F_{jk}=8\langle \delta_j\mathcal F\,\delta_k\psi-
 \delta_k\mathcal F\,\delta_j\psi+\delta_j k\,\delta_k\mathcal A-
 \delta_k k\,\delta_j\mathcal A\rangle .                         \tag{3}
\]
This derives the sign and factor eight independently of a fit to a response. On a vacuum annulus with tangent variations the divergence of the current vanishes. Closed angular sections and zero total time frequency give equality at any two radii where that solution exists. No cap cancellation is asserted at an arbitrary time of a transient.

To convert the stationary computation to (1) with a slow derivative, subtract the **fixed** round Killing field \(R=X(-x/4)^\sharp=\partial_y/4\) from \(W\), and add \(\mathcal L_R\) to the time derivative of the background fields. Both the deformation tensor and the advective derivative of \(\Pi\) are unchanged. The old expression minus the new expression in (2), divided by eight, is \(-\delta\langle\mathcal A\,\Pi(R)\rangle\). This exact term drops from (3). The frequency rule follows from \(\mathcal L_R Y_i=m_iY_i/4\). A driven spin variation inside \(R\) would invalidate the exact-term argument. Terms in static cut data already of first spin order cannot enter a product with the remaining first-order rate. A static constant surface gravity times a varying total area is excluded by fixing the mass and area zero modes. This change of coordinates suffices at the horizon. It makes no claim that the two exterior metrics coincide.

## 2. Linear input and solvability

In the Schwarzschild exterior write \(\rho=r-1,\ f=(\rho-1)/(\rho+1)\). For a static electric mode take the line element
\(-f e^{2P}dt^2+e^{-2P}[f^{-1}dr^2+r^2e^c q]\) to linear order, with the angular harmonic suppressed. For a magnetic mode replace \(dt\) by \(dt-A X Y\) in the time term. The angular trace-free equation fixes the electric radial lapse in this gauge. The remaining linear equations reduce to
\[
 [(\rho^2-1) P']'-(\lambda+4/(\rho^2-1))P=0,\qquad
 c'=-4P/(\rho^2-1),\qquad
 (\rho^2-1) A''+4 A'-\lambda A=0 .
\]
For \(d_\ell=\ell!/(2\ell-1)!!\) and unit growing coefficients the regular solutions are
\[
 P={d_\ell(\rho^2-1)P_\ell''\over\ell(\ell-1)},\quad
 c={-4d_\ell P_\ell'\over\ell(\ell-1)},\quad
 A={2(\ell+1)(\ell+2)d_\ell\over\ell}
 {}_2F_1(\ell,-\ell-1;2;(1-\rho)/2).
\]
Here \(P_\ell\) is the Legendre polynomial normalized at one. Differentiating its equation twice gives the polar equation, and the angular trace \((\rho^2-1)c''+4\rho c'-(\lambda-2)c=0\) fixes the additive constant in \(c\). Writing \(A=\sum A_n(\rho-1)^n\) gives \(A_{n+1}/A_n=(\ell+n)(\ell+1-n)/[2(n+1)(n+2)]\), terminating at \(\ell+1\). Multiplying these ratios gives the normalization above. The other Frobenius branches are excluded by regularity for the static tides. In advanced coordinates the finite \(rA\) component is removed by a radial angular displacement vanishing at the cut. Hence \(C_H=c(1)\), and \(\Pi_H=-A(1)XY/4\) follows from \(-\partial_r g_{vA}/2\) in the normal chart. The flat radial curl converts the growing shift to the magnetic scalar by \(i(\ell+1)/2\). We obtain
\[
 C=\sum C_iY_i,\qquad \mathcal F=\sum F_iY_i,\qquad
 C_E=-2\lambda p\,a_E,\quad F_B=-iL p\,a_B,\quad C_B=F_E=0.       \tag{4}
\]
In this section \(F_i\) with one index is a scalar amplitude, distinct from the current \(F_{jk}\).

On each of \(dY,XY\), \(D\cdot S=(2-\lambda)/2\), from commuting derivatives using the unit Ricci curvature. Since \(\Delta U=-\dot{\mathcal A}\), the linear fields in the slow frame are
\[
 w_E={C_i\nu_i\over\lambda_i}dY_i,\quad
 k_E={2-\lambda_i\over2\lambda_i}C_i\nu_iY_i,\qquad
 w_B={-2F_i\nu_i\over L_i}XY_i,\quad k_B=0 .                   \tag{5}
\]
All inversions on ranks at least two are nonsingular. The constant stream function has no effect, the mean expansion fixes the area mode and the constant pressure is fixed separately. The coexact rank-one kernel consists of rotations. A nonzero source there requires a charge balance. No inverse at rank one is used here. In particular a generic forced stationary Stokes problem on a closed horizon cannot simply be solved at fixed spin through every order. The same-parity torque at second tidal order drives the spin, or needs an external support. It is orthogonal to the test legs in this exchange. See [the charge analysis](SPIN.md) for the mixed sector.

Static spinless pair data obey the static time reversal grading. \(\mathcal A_{ij}\) may come from EE or BB, \(\Pi_{ij}\) from EB. In either EEB or BBB such a pair is tested against the opposite linear type in (2). The linear map (5) has no cross term, including the contribution from varying a pair field in (2). The two possible pair insertions therefore both vanish for regular ranks. Equivalently a same-type static pair contributes a longitudinal velocity with no coexact projection on the magnetic test. The EB pair contributes a transverse source with no gradient projection on an electric test. This is why we may take \(\mathcal A=1+\sum C_iY_i\) and no higher \(\Pi\) in the projected calculation, subject to the rotation condition. Corrections of order \(\nu\) to these static data enter at two derivatives. The proof uses the grading and fixed controls, rather than a claim about arbitrary nonlinear source redefinitions.

## 3. Evaluation without interpolation or a fit

Retain the bilinear source on the left of (1) after moving \(C\,dk\) across. Denote it by
\[
 N=-D\cdot(dC\otimes w)^{\rm STF}+\mathcal F K w
                  + C(\dot\Pi-dk),                              \tag{6}
\]
where the two complementary legs occur in both orders. Write \(\theta_i\) for the coefficient of \(\delta X_i\) in (2) divided by eight, with all scalar amplitudes included. Testing (1) against \(dY_i\) or \(XY_i\) and using their opposite squared norms gives
\[
 \theta_i^E={C_i\over\lambda_i}\langle dY_i\cdot N\rangle,\qquad
 \theta_i^B={2 F_i\over L_i}\langle XY_i\cdot N\rangle .           \tag{7}
\]
Here we have discarded static pair insertions only after projecting by type. In this representative \(D\cdot w_{jk}=0\). To check signs, put \(n_i=\langle Y_iY_{\ell_i,-m_i}\rangle\). Pairing the second-order equation with \(dY_i\) gives \(\lambda_i n_i k_{jk,-m_i}=\langle dY_i\cdot N\rangle\). Pairing with \(XY_i\) gives \(L_i n_i\psi_{jk,-m_i}/2=-\langle XY_i\cdot N\rangle\), since the paired norm of \(XY_i\) is \(-\lambda_i n_i\). The magnetic variation in (2) contributes a further minus sign. The coexact part is eliminated using the same eigenvalue as in (5).

Here is the angular step responsible for the quartic polynomial. Set \(a=Y_1,b=Y_2,c=Y_3\) temporarily, and \(P=\langle c\{a,b\}\rangle\). The bracket integral is alternating by the divergence theorem. Write \(I(a,b,c)=\langle D^2a(db,Xc)\rangle\). Integration along \(Xc\) makes it skew in the first two arguments. Differentiating the bracket and integrating its gradient against \(db\) gives
\[
 I(a,b,c)+I(b,c,a)=-\lambda_b P .
\]
Indeed \(db\cdot d\{a,c\}\) integrates to \(-\lambda_b P\) and its second differentiated term integrates to \(-I(c,b,a)=I(b,c,a)\). The cyclic system gives \(2I(a,b,c)=(\lambda_c-\lambda_a-\lambda_b)P\). Removing the trace adds \(\lambda_a P/2\). The result and the rotated version are
\[
 \begin{split}
 \langle S(da)(db,Xc)\rangle&=(\lambda_c-\lambda_b)P/2,\\
 \langle S(Xc)(da,db)\rangle&=(\lambda_a-\lambda_b)P/2 .
 \end{split}                                                     \tag{8}
\]
The second line is minus the symmetrized \(I(c,a,b),I(c,b,a)\), since \(K\) is parallel and skew. This calculation does not assume any upper bound on rank.

For EEB factor out \(U=C_1 C_2 F_3P/(\lambda_1\lambda_2 L_3)\). In \(\theta_1\), the \(\nu_2\) coefficient comes solely from the force in (6) and gives \(L_3 U\). For the \(\nu_3\) coefficient the strain and connection terms give, before removing \(\lambda_2 L_3\),
\[
 -{\lambda_3-\lambda_2\over L_3}+{1\over\lambda_3}
       ={\lambda_2-2\over L_3}.
\]
Thus it is \(L_2 U\). For the magnetic reading at rate \(\nu_2\), the rotated strain and pressure give
\((\lambda_1-\lambda_2+\lambda_2-2)/(2\lambda_2)\)
before multiplying by \(2C_1C_2F_3P/L_3\). This gives \(L_1 U\). Interchanging the electric legs changes the sign of \(P\). The three results are
\[
 (\theta_1,\theta_2,\theta_3)=U
 (L_3\nu_2+L_2\nu_3,\ -L_3\nu_1-L_1\nu_3,\ L_1\nu_2-L_2\nu_1).
\]
For BBB only \(\mathcal F K w\) survives. Equation (7) gives
\(\theta_i=4 P(\prod F_r/L_r)(L_k\nu_j-L_j\nu_k)\).

To convert the remaining integral to Cartesian normalization, use
\(\{a,b\}=i\,n\cdot(\nabla a\times\nabla b)\)
for the restricted solid polynomials. The two differentiated legs have \(1/(\ell-1)!\) factors. In the moment of \(N-1\) unit vectors, each pairing carries \(1/N!!\), obtained by tracing the isotropic moment down to rank zero. The explicit \(n\) next to epsilon must pair with slot three because pairing with either differentiated slot antisymmetrizes two indices of one symmetric tensor. There are \(\ell_3\) choices. Traces inside a leg vanish. The remaining counts are exactly the three \(k_{ij}\), with \(\prod(\ell_i-1)!/\prod k_{ij}!\) pairings from partitioning and bijecting the remaining indices. Thus
\[
 a_1a_2a_3 P=iT/D .                                               \tag{9}
\]
Odd moments, missing partners and failed triangles all give zero. In (4) the single magnetic \(-i\) cancels \(i\) in (9), whereas three such factors give a minus sign. Consequently with \(Z=4p_1p_2p_3T/D\) both answers take the form
\[
 \theta=Z(C_*\nu_2-B_*\nu_3,\ A_*\nu_3-C_*\nu_1,\ B_*\nu_1-A_*\nu_2),
\]
where \((A_*,B_*,C_*)=(-L_1,-L_2,+L_3)\) for EEB and all three are negative for BBB. Equation (3) means \(F_{jk}=8(\theta_k-\theta_j)\) on these labelled modes. Using the frequency sum gives
\[
 8Z(A_*+B_*+C_*)\nu_i=-48\,\tau T\nu_i .
\]
This proves the signed factor from the local vacuum equations. It also explains why the equal-weight representative of the response can differ from the actual three readings by a common term.

## 4. Work, torque and the variational obstruction

The displayed matrix for \(\theta\) is skew even before imposing frequency conservation. For arbitrary real time histories polarize the cubic coefficient with one undifferentiated leg and two velocity legs. The two ways of placing the velocities cancel. An independent geometric check is to contract (1) with \(W\), integrate by parts, and use \(D\cdot w=-\dot{\mathcal A}\). The force drops out pointwise. One obtains
\[
 \langle k\dot{\mathcal A}-w\cdot\dot\Pi\rangle
       =-\langle \mathcal A^{-1}\Sigma:\Sigma\rangle .
\]
Thus the cubic shear power is exactly zero in these sectors. A residual rotation equation at quadratic order pairs to zero with the first-order rank \(\ge2\) field in this identity. Equivalently use the explicit shear projection in [flow.cpp](metric/flow.cpp). This says nothing about the positive quadratic heating of a real tide or about even-magnetic cubic sectors. In the stationary problem the drive is the axial rotation. The work identity with \(\nu_i=m_i/4\) is the vanishing axial torque, equivalently \(\sum m_i R_i=0\) since any common reading drops out. Transverse torque is a different observable.

A precise uniqueness statement is useful. On the balanced plane \(u+v+w=0\) take the differences \((R_1-R_3,R_2-R_3)\) after factoring \(T\). If the linear map on this plane has matrix \(P\), zero torque for all \(u,v\) implies \(P_{11}=P_{22}=0,\ P_{12}=-P_{21}\), by the three tests \((1,0),(0,1),(1,1)\). Hence there is a unique \(t=P_{21}/3\) giving the cyclic differences \(3t(u,v,w)\). The hypothesis of a linear map holds here by (6)–(9). Rotation covariance alone does not demonstrate it. An arbitrary extension to three dimensions need not be skew. For example adding a matrix whose rows are identical changes no difference and no torque on the plane. Our explicit formula supplies a skew representative.

In the \(R=2\theta\) normalization split off the mean of the three starred coefficients. The common-coefficient representative is \(-4\tau T(\nu_j-\nu_k)\) in slot \(i\), with \(M^{N+2}\) restored for a physical time derivative. The remaining two-form is closed on the labelled three-plane and invisible to exchange. For real coordinates \(x_i\) on this plane the representative has components \(R_i=B_{ij}\dot x^j\) (velocity in the second slot, or \(-\iota_{\dot x} B\)). Here \(B\) denotes the two-form
\[
 -4\tau T(x_3 dx_1\wedge dx_2+x_1 dx_2\wedge dx_3+x_2 dx_3\wedge dx_1).
\]
Its exterior derivative is \(-12\tau T\,dx_1\wedge dx_2\wedge dx_3\). Nonzero polarization excludes a local one-form coupling on the same variables since \(d^2=0\). A smooth first-order action producing only a velocity-linear force for arbitrary histories has zero velocity Hessian and reduces to a one-form plus a scalar. An ordinary static potential is already excluded by unequal mixed readings, as proved by the rectangle argument in [Gyro.lean](lean/Gyro.lean). A nonzero complex multilinear component witnesses a nonzero real tensor. For an admissible channel one can also choose three complex null vectors and take their STF powers. Nonzero determinant and nonzero mutual inner products give nonzero \(T\). Thus zero for a special row does not restore a potential for the channel. This obstruction leaves open enlarged dynamics, internal variables, doubled fields and nonlocal response.
