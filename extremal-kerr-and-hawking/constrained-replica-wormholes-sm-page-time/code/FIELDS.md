# Four-dimensional fields, constraints and scattering channels

The computation uses free massless fields and linearized vacuum gravity on Schwarzschild. This note derives the real radial equations, including the normalization of the two gravitational currents, and derives the signed-spin equation independently of any assumed decoupling formula. The [symbolic check](fields/derive.py) expands the coordinate curvature, checks the differential substitutions for arbitrary angular eigenvalue and frequency, and checks the determinants of the integer-spin curvature maps. Run **python3 -B fields/derive.py** with SymPy. It uses exact identities. The analytic boundary conditions and the interval computation are separate.

The [numerical engine](cpp/wave.hpp) labels families by twice their physical spin and uses integer index \(l=j-1/2\) for the spinor. Its spinor method **L()** returns \(\kappa^2\), whereas \(L\) in the signed-spin equation below means \(j(j+1)\). Here \(z=\cos\theta\) is angular. The engine reuses the letter \(z\) for inverse radius.

## Geometry and angular basis

Scale lengths and time by \(R=2GM\), use signature \((-+++)\), put \(q=-iw,\ w=R\omega>0\), and suppress \(e^{qt}\). For a diagonal static spherical metric with entries \(-e^{2\psi}f,f^{-1},r^2\Omega_{AB}\), the mixed angular connections are
\(\Gamma^A_{bB}=r_b\delta^A_B/r,\ \Gamma^a_{AB}=-r\nabla^a r\,\Omega_{AB}\), where lower-case Latin indices run over time and radius. Inserting them into the Ricci contraction gives
\[
 R_{ab}={}^{(2)}R_{ab}-2\nabla_a\nabla_b r/r,\qquad
 R_{AB}=(1-f-r\Box_2 r)\Omega_{AB}.
\]
The two-dimensional Ricci tensor is pure trace (the curvature tensor has one independent entry). The difference of the radial and temporal mixed components in vacuum yields \(2f\psi'/r=0\). Time normalization at infinity sets \(\psi=0\), so \(\Box_2 r=f'\) and \((rf)'=1\). Fix the \(1/r\) coefficient by the mass at infinity. In these units
\[
 f=1-1/r,\quad \Delta=r(r-1),\quad x=r+\log(r-1),\quad
 D=\partial_x=f\partial_r,\qquad r>1 .
\]
Primes on radial fields denote \(r\)-derivatives. The real potentials use the sign \(D^2u=(q^2+V)u\).

Take a scalar harmonic \(Y\) on the unit sphere, normalized in squared integral, and \(L=\ell(\ell+1)\). The flat Laplacian applied to \(r^\ell Y\) gives \(\nabla^2_\Omega Y=-LY\) for harmonic polynomials. Removing traces leaves \(\binom{\ell+2}{2}-\binom{\ell}{2}=2\ell+1\) independent polynomials. In detail the flat Laplacian of \(r^{2j}H_k\) for a harmonic homogeneous \(H_k\) is \(2j(2k+2j+1)r^{2j-2}H_k\), giving the decomposition by induction. Restrictions of polynomials are dense on the sphere, hence this exhausts the scalar modes.

Write \(\nabla_A\) for the spherical derivative. The gradient and its quarter-turn \(X_A\) have squared integrals \(L\). Choose the orientation with \(X_\phi=(1-z^2)Y_z\) for zonal \(Y(z)\), \(z=\cos\theta\). The symmetric trace-free parts of \(\nabla_A\nabla_B Y\) and \(\nabla_{(A}X_{B)}\) have divergences \(-(L-2)/2\) times the corresponding vectors and squared integrals \(L(L-2)/2\). These identities follow by commuting derivatives with \({\rm Ric}_{AB}=\Omega_{AB}\) and integrating by parts. The vector expansion follows by expanding the divergence and curl and inverting the scalar Laplacian off constants. The residual vanishes since the integrated sum of squared divergence and curl is \(\int(|\nabla v|^2+|v|^2)\). Likewise the divergence of a trace-free tensor has no \(\ell=1\) part by integration against the zero tensor harmonics there. Invert the displayed divergence relation. The residual vanishes by
\[
 2\int|\operatorname{div}T|^2=\int(|\nabla T|^2+2|T|^2).
\]
Indeed for a symmetric trace-free two-tensor the squared antisymmetrized derivative \(|\nabla_iT_{jk}-\nabla_jT_{ik}|^2\) equals \(2|\operatorname{div}T|^2\) in an orthonormal frame. Expand its square, integrate the mixed term by parts and commute the two derivatives using the unit sphere curvature to get the identity.

All the bosonic reductions can be performed on the zonal mode. Rotations of the zonal polynomial \(P_\ell(\mathbf a\cdot\mathbf n)\) span the scalar multiplet. To see it, the harmonic projections of \((\mathbf a\cdot\mathbf n)^\ell\) are zonal by invariance about \(\mathbf a\), and these powers span before projection by polarization. Gradient, rotation in the tangent plane and trace-free Hessian commute with the rotations. This also explains why using one axis in the curvature calculation below leaves the full multiplicity intact.

## Real scalar and transverse electromagnetic modes

Varying \(-\int\sqrt{-g}\,(\partial\phi)^2/2\) gives \(\Box\phi=0\). For \(\phi=uY/r\) the radial derivative in \(\Box\) gives \(r^{-2}\partial_r[f(ru'-u)]\). The angular and time terms give \(-Lu/r^3-q^2u/(rf)\), hence
\[
 V_0=f(L/r^2+1/r^3),\qquad \ell\ge0.
\]
There is one real oscillator channel per harmonic at a given positive frequency.

For Maxwell take \(F=dA\) and vary \(-\int\sqrt{-g}\,F_{\mu\nu}F^{\mu\nu}/4\). The equations are \(dF=d{*F}=0\). In the odd sector \(A_A=uX_A,\ A_a=0\). In \(z,\phi\) coordinates put \(b=1-z^2\). Then \(F_{t\phi}=qubY_z,\ F_{r\phi}=u'bY_z,\ F_{z\phi}=-LuY\), since \((bY_z)_z=-LY\). The only nontrivial divergence is
\[
 \partial_\mu(r^2 F^{\mu\phi})
 = Y_z[(fu')'-q^2u/f-Lu/r^2]=0,\qquad
 V_1=fL/r^2,\quad \ell\ge1 .
\]
The reduced action is \(L/2\) times the integral of \(\dot u^2-(Du)^2-V_1u^2\) in \(t,x\), directly by the angular norms. The four-dimensional Hodge star exchanges odd and even field strengths, preserves stress energy by contraction of two volume forms, and squares to \(-1\) on two-forms. For \(\ell\ge1\) there is no flux obstruction to a potential for the dual since the sphere integral vanishes. Equivalently a closed field at \(q\ne0\) has potential \(\iota_{\partial_t}F/q\) by the Lie derivative formula. Thus both channels have the same transmission. The \(\ell=0\) magnetic and electric fluxes are constant by the two closedness equations and carry no positive-frequency waves.

## Two-component Weyl field

Use Pauli matrices \(\sigma_i\) with \(\sigma_3\) along the radial leg and \(\sigma_1,\sigma_2\) along the angular legs. The orthonormal coframe is
\[
 e^0=\sqrt f\,dt,\quad e^3=dr/\sqrt f,\quad
 e^1=r\,d\theta,\quad e^2=r\sin\theta\,d\phi.
\]
From \(de^a+\omega^a{}_b\wedge e^b=0\) and metric compatibility the independent connection forms are
\(\omega^0{}_3=f'e^0/(2\sqrt f),\
\omega^1{}_3=\sqrt f\,e^1/r,\
\omega^2{}_3=\sqrt f\,e^2/r,\
\omega^2{}_1=\cot\theta\,e^2/r\).
For gamma matrices with anticommutator \(2\eta^{ab}\), compatibility with Clifford multiplication gives
\(\partial_\mu+\omega_{ab\mu}\gamma^a\gamma^b/4\) by commuting the product with each gamma matrix. Contracting with \(\gamma^a e_a^\mu\) in the massless Dirac equation shifts \(\partial_r\) by \(1/r+f'/(4f)\) and \(\partial_\theta\) by \(\cot\theta/2\). Multiply by \(-\gamma^0\sqrt f\), restrict to the chiral block with \(-\gamma^0\gamma^i=\sigma_i\), and write the physical spinor as \(r^{-1}f^{-1/4}\psi\). The equation is
\[
 \left[\partial_t+\sigma_3 D+
 {\sqrt f\over r}\{\sigma_1(\partial_\theta+\tfrac12\cot\theta)
                    +\sigma_2\csc\theta\,\partial_\phi\}\right]\psi=0 .
\]
The other chirality is obtained by spatial parity. Both the radial rescaling and the spin connection matter for the flux.

The polar frame winds once around each pole, giving a minus sign under \(2\pi\) in its spin lift \(\exp(i\phi\sigma_3/2)\). Put
\[
 \psi=e^{qt+im\phi}(F(r)U(\theta),G(r)V(\theta))^T,\quad
 m\in\mathbb Z+\tfrac12,\qquad
 A_\pm=\partial_\theta+\tfrac12\cot\theta\ \pm m\csc\theta .
\]
Take \(A_-U=\kappa V,\ A_+V=-\kappa U\). With measure \(\sin\theta\,d\theta\), \(A_+^*=-A_-\). The equation for \(U\) is
\[
 (b U_z)_z+
 \left[\kappa^2-\tfrac14-
 {m^2+1/4-mz\over b}\right]U=0 .
\]
Factor \(U=(1-z)^{a/2}(1+z)^{c/2}P(z)\), where \(a=|m-1/2|,\ c=|m+1/2|\) are the regular pole exponents in polar distance. Singular powers and the logarithmic solution at a repeated root are excluded by regularity in a smooth frame. Setting \(p=(a+c)/2=|m|\) gives
\[
 bP''+[c-a-(a+c+2)z]P'
   +[\kappa^2-\tfrac14-p(p+1)]P=0 .
\]
The negative differential part is symmetric in measure \((1-z)^a(1+z)^c dz\) by integration by parts. It preserves degree and on the leading power of degree \(n\) gives eigenvalue \(n(n+a+c+1)\). Orthogonalizing powers therefore gives a complete eigenbasis by polynomial density in this finite measure. Reversing the signs of \(m\) gives the same spectrum for the lower component. Thus neither angular operator has a regular zero mode. Take
\[
 j=|m|+n,\qquad \kappa=j+\tfrac12=1,2,\ldots,\qquad
 L=j(j+1)=\kappa^2-\tfrac14 .
\]
For each \(j\) there are \(2j+1\) choices of \(m\). The two angular components have equal norm by adjointness. Changing the sign of \(\kappa\) just changes the basis sign of \(V\) and \(G\). There is one radial system per \(j,m\) at fixed particle sign and chirality.

Put \(W=\kappa\sqrt f/r\). The radial equations and their real partners are
\[
 (D+q)F=WG,\quad (D-q)G=WF,\qquad
 D^2u_\pm=(q^2+W^2\pm DW)u_\pm,\quad u_\pm=F\pm G .
\]
Indeed \(Du_\pm=\pm Wu_\pm-q u_\mp\), also giving an inverse since \(q\ne0\). For unit angular norms the current integrated over a sphere is
\[
 |F|^2-|G|^2=\operatorname{Re}(\bar u_+u_-)
 =w^{-1}\operatorname{Im}(\bar u_+Du_+).
\]
It follows either from the radial equations or by integrating \(r^2\sqrt f\) times the original spinor's radial Pauli current. Both ends have \(W\to0\), with \(F\) right-moving and \(G\) left-moving. The partner map preserves transmission. It does not duplicate channels. With \(y=\sqrt f\),
\[
 V_{1/2,+}=\tfrac{\kappa}2 y(1-y^2)^2(1+2\kappa y-3y^2).
\]
The bracket has a negative root and a root at least one. Factoring it gives strict log concavity of this potential on \(0<y<1\), hence a single positive barrier even for \(\kappa=1\).

The negative-frequency solutions of a complex Weyl field quantize as antiparticles. Their probabilities agree by conjugation of the real partner equation. A Weyl species including its antiparticle has multiplicity \(2(2j+1)\), and a massless Dirac species including all particle, antiparticle and helicity states has \(4(2j+1)\). The two counts assume all listed states radiate freely. For massive neutrinos the scale-free equations above do not apply.

## Spin two from linearized Ricci curvature

In vacuum the Einstein equation is equivalent to \(R_{\mu\nu}=0\) by tracing. Its linearization about this background is \(\delta R_{\mu\nu}=0\). The metric variation \(h_{\mu\nu}\) changes under an infinitesimal coordinate displacement by \(\nabla_\mu\xi_\nu+\nabla_\nu\xi_\mu\). For \(\ell\ge2\) use the two angular components of \(\xi_A\) to set both trace-free tensor coefficients to zero, possible by the nonzero norms above. The two remaining base components proportional to \(Y\) enter additively in the gradient part of \(h_{aA}\), so set that part to zero as well. This fixes the gauge within each such multiplet. The remaining fields in the two parities are
\[
 \begin{array}{ll}
 \text{odd}& h_{tA}=p X_A,\quad h_{rA}=h X_A,\\
 \text{even}& h_{tt}=f A Y,\quad h_{tr}=B Y,\quad
 h_{rr}=C Y/f,\quad h_{AB}=r^2 K\Omega_{AB}Y .
 \end{array}
\]
Here \(h\) without indices is a radial amplitude, \(B\) is a metric component and \(A,B,C,K\) depend on radius.

For reproducibility the full prescription for generating the equations below is short. Use coordinates \((t,r,z,\phi)\) and \(g_i=(-f,1/f,r^2/b,r^2 b)_i\), with \(b=1-z^2\). For each \(i\) use the ordinary diagonal background connection
\[
 \Gamma^i_{jk}=(\partial_jg_{ik}+\partial_kg_{ij}-\partial_i g_{jk})/(2g_i),\qquad
 C^i_{jk}={\partial_j h_{ik}+\partial_k h_{ij}-\partial_i h_{jk}
                   -2\sum_m h_{im}\Gamma^m_{jk}\over 2g_i}.
\]
The second expression follows by varying also the inverse metric. Form
\[
 T^i{}_{jkl}=\partial_k C^i_{lj}
       +\sum_m(C^i_{km}\Gamma^m_{lj}+\Gamma^i_{km}C^m_{lj})-(k\leftrightarrow l),
 \qquad E_{jl}=\sum_i T^i{}_{jil}.
\]
On perturbed quantities use \(\partial_t=q,\ \partial_\phi=0\) and eliminate \(Y_{zz}=(2zY_z-LY)/b\) after each differentiation. These are all the rules used to compute \(\delta R_{jl}=E_{jl}\).

### Odd sector

The \(z\phi\) and \(r\phi\) entries are
\[
 E_{z\phi}={2zY_z-LY\over2f}[f(fh)'-qp],\quad
 E_{r\phi}=-{q bY_z\over2f}\left[p'-qh-{2p\over r}
                                      -{(L-2)fh\over qr^2}\right].
\]
The only other possible entry, \(2E_{t\phi}/(bY_z)\), is
\((L/r^2-2/r^3)p+q f(h'+2h/r)-fp''\).
It vanishes by substituting the preceding two equations and their derivatives. Zonal projections here and below are identities as functions of angle. Division by an angular coefficient means comparison in a nonzero harmonic, with no division at its nodes.

Set \(Q=fh/r\). The first equation gives \(qp=D(rQ)\). The second gives
\(D^2(rQ)=q^2rQ+2fD(rQ)/r+(L-2)fQ/r\). Expanding the derivative and cancelling the \(DQ\) terms yields the Regge–Wheeler equation
\[
 D^2Q=(q^2+V_{\rm RW})Q,\qquad V_{\rm RW}=f(L/r^2-3/r^3).
\]
The formulas \(h=rQ/f,\ p=D(rQ)/q\) reconstruct the metric, so no extra radial solutions enter.

### Even sector

The angular difference \(b E_{zz}-E_{\phi\phi}/b=(A-C)(2zY_z-LY)/2\) imposes \(A=C=H\). The entries \(E_{tr},E_{tz},E_{rz}\), with respective prefactors \(-qY,fY_z/2,Y_z/2\) removed, give the residuals of
\[
 \begin{split}
 K'&={L B\over2qr^2}+{H\over r}-{(2r-3)K\over2\Delta},\\
 B'&={q(H+K)-B/r^2\over f},\\
 H'&=K'+{qB\over f}-{H\over\Delta}.
 \end{split}                                                    \tag{1}
\]
In each case the residual is left minus right. The remaining angular entry gives
\[
 {2b E_{zz}\over Y}
 =2(r-1)H'-2qr B+2H+(L-2+q^2r^2/f)K-(4r-3)K'-\Delta K'' .
\]
Use (1) also to differentiate \(K'\). With \(\lambda=(L-2)/2,\ J=\lambda r+3/2\), the entry reduces to
\[
 {2b E_{zz}\over Y}=
 {2L\Delta+4q^2r^4-4r^2+6r-3\over4\Delta} K
 -{L+4q^2r^3\over4qr^2} B - {J\over r}H .                        \tag{2}
\]
In particular \(H\) is algebraic. Substituting it into the first two equations of (1) gives a system for \(K,B\). Differentiating (2) along this system gives the third equation of (1). As a further check, the contracted Bianchi identity is obtained by cyclically commuting three covariant derivatives and contracting twice. Linearizing it about vacuum gives \(\nabla^\mu(E_{\mu\nu}-g_{\mu\nu}E^\alpha{}_\alpha/2)=0\). If only \(E_{tt},E_{rr}\) remain, the angular equation forces the trace to vanish for \(\ell>0\), then the temporal equation forces \(q E_{tt}=0\), giving both zero. The [check](fields/derive.py) substitutes directly into every Ricci entry as well.

Use a linear combination that cancels \(H\) in (1). The coefficient ratio in \(K',B'\) gives the combination \(r^2K-(r-1)B/q\). Dividing by \(J\) gives the Zerilli field
\[
 Z={r^2 K-(r-1)B/q\over J},\qquad
 g_Z={\lambda(\lambda+1)r^2+(3\lambda r+3)/2\over r^2 J}.
\]
Substitution first into \(D Z\) and then into \(D(K-g_Z Z)\) gives
\[
 DZ=K-g_ZZ,\qquad D^2Z=(q^2+V_{\rm Z})Z,\qquad
 V_{\rm Z}={f\over r^3J^2}
 \left[2\lambda^2(\lambda+1)r^3+3\lambda^2 r^2+
                   \tfrac92\lambda r+\tfrac94\right].
\]
These two identities transform the full first-order system by an invertible linear change of variables, since \(K=DZ+g_ZZ\), \(B=q(r^2K-JZ)/(r-1)\) and \(H\) is given by (2). In particular this potential and the odd one are independently consequences of the vacuum field equations.

### Missing low multipoles

For \(\ell=0\) a radial displacement removes \(K\), and a time displacement removes \(B\) by a first-order radial equation. The \(tr\) Ricci equation then gives \(q C/r=0\), and \(2b E_{zz}/Y=(r-1)A'\) gives \(A'=0\). A time reparametrization removes \(A\). There is no odd monopole. At \(\ell=1\) the odd angular vector is Killing. The \(r\phi\) equation gives \(p'-2p/r=qh\). The displacement \(\xi_A=(p/q)X_A\) generates exactly both amplitudes.

For the even dipole the trace-free angular tensor vanishes, and one can still remove the two mixed components. Residual shifts preserving these zeros have
\(\xi_A=r^2\chi\nabla_A Y,\ \xi_a=-r^2\partial_a\chi\,Y\) with the common time dependence understood. The condition \(A=C\) can now be imposed by this shift since its effect on \(A-C\) has nonzero leading term \(2 f r^2\chi''\). The remaining vacuum system satisfies (1)–(2) with \(L=2,\ J=3/2\), hence has at most two integration constants. The homogeneous residual gauge equation has two constants and maps injectively to this solution space. Indeed a zero metric shift would imply \(0=\delta K=-2\chi-2rf\chi'\) and \(0=\delta h_{tt}/Y=-(2q^2r^2+rf')\chi\) after that substitution, forcing \(\chi=0\). Thus the dipole has no local radiative polarization. This argument concerns \(w>0\). Variations of conserved charges or choices of asymptotic frame do not count as oscillator channels.

### Physical flux normalization

A scalar Wronskian is sufficient if the same constant converts it into the gravitational flux at both ends. This can be checked within the metric reduction. Foliating by \(r\) with induced metric \(\gamma\), shift \(N_i\) and radial lapse \(\nu\), define
\(k_{ij}=(\gamma'_{ij}-\mathcal D_i N_j-\mathcal D_j N_i)/(2\nu)\), with \(\mathcal D\) intrinsic. Dropping total derivatives in the Einstein action gives a radial kinetic density proportional to \(\nu\sqrt{-\gamma}(k^2-k_{ij}k^{ij})\), where \(k\) is the trace. To obtain it one can use proper normal coordinates locally. There \(\Gamma^\perp_{ij}=-k_{ij},\ \Gamma^i_{\perp j}=k^i_j\), giving \(R=R[\gamma]-2\partial_\perp k-k^2-k_{ij}k^{ij}\). Integrating by parts with \(\partial_\perp\sqrt{-\gamma}=k\sqrt{-\gamma}\) gives the kinetic term. In general radial coordinates the normal derivative is \((\partial_r-\mathcal L_N)/\nu\), and the acceleration term is a divergence. Differentiating with respect to \(\gamma'\) therefore gives, up to a common orientation and the action constant, the momentum
\(\Pi^{ij}=\sqrt{-\gamma}(k^{ij}-\gamma^{ij}k)\).
The antisymmetrized second variation gives the sphere-integrated symplectic flux
\[
 \mathcal J=\int(\bar h_{ij}\delta\Pi^{ij}
                    -h_{ij}\overline{\delta\Pi^{ij}})\,d^2\theta .
\]
On shell it is independent of \(r\), since mixed action variations commute, boundary-of-sphere terms integrate to zero, and paired frequencies cancel the time dependence. Pairing instead with a time translate's infinitesimal generator multiplies the complex wave by \(q\), giving the same conversion from symplectic to Killing-energy flux at both ends.

For odd perturbations only the \(tA\) components contract. The terms of \(\delta\Pi^{tA}\) proportional to \(p\) drop from the antisymmetrization, leaving \(-\sqrt\Omega(p'-qh)X^A/2\). Thus
\[
 \mathcal J=-L[\bar p(p'-qh)-p(\bar p'+q\bar h)]
   ={L(L-2)\over w^2}(\bar Q DQ-QD\bar Q).
\]
For even perturbations let \(u_t=1/(2\Delta),\ u_a=1/r\), so the background mixed extrinsic eigenvalues are \(\sqrt f\,u_i\), with the angular entry twice. Their variations divided by \(\sqrt f\,Y\) are
\[
 b_t=-H'/2+q B/f-H u_t/2,\qquad b_a=K'/2-Hu_a/2 .
\]
The induced metric's fractional variations are \((-H,K,K)Y\). Hence the diagonal components of \(\delta\Pi^{ii}\gamma_{ii}\) divided by \(fr^2\sqrt\Omega\,Y\) (no sum) are
\[
 P_t=-2b_a-2u_a(K+H/2),\qquad
 P_a=-b_t-b_a+H(u_t+u_a)/2.
\]
Using (1)–(2) in
\[
 \mathcal J=fr^2[-\bar H P_t+2\bar K P_a+H\bar P_t-2K\bar P_a]
       ={L(L-2)\over4}(\bar Z DZ-ZD\bar Z)
\]
proves the conversion. Both constants are strictly positive in the radiative range. They cancel in the incident-to-transmitted flux comparison within each parity.

### Equality of transmissions

Set \(\alpha=2\lambda(\lambda+1)/3,\ \mathcal W=\alpha+3f/(2rJ)\). Direct differentiation gives
\[
 V_{\rm RW}=\mathcal W^2-D\mathcal W-\alpha^2,\qquad
 V_{\rm Z}=\mathcal W^2+D\mathcal W-\alpha^2 .
\]
The factors \((-D+\mathcal W)(D+\mathcal W)\) and their reverse are consequently the shifted Schrödinger operators. Applying \(D+\mathcal W\) sends an odd radial solution to a polar one, and applying the reverse factor back gives \((w^2+\alpha^2)Q\). This is bijective on the real frequencies used here. Both ends have \(\mathcal W\to\alpha\). For a left-ingoing solution normalized to \(e^{-iwx}\), divide its transform by \(\alpha-iw\). The incident coefficient of \(e^{-iwx}\) at infinity is unchanged, and the reflected coefficient is multiplied by \((\alpha+iw)/(\alpha-iw)\), of modulus one. Thus the transmission probabilities agree exactly at every \(w>0,\ell\ge2\). This result makes no assertion at an algebraically special imaginary frequency.

## Bardeen–Press and the signed-spin radial equation

To fix conventions compare the separation variables of [Teukolsky's 1973 paper, §4](https://blackholes.tecnico.ulisboa.pt/gritting/pdf/black_holes/Teukolsky_Perturbations-of-a-Rotating-Black-Hole-I.pdf#page=7). Only Schwarzschild is used here. We derive the equation by exhibiting the fields and their invertible maps, without taking a decoupled equation as input.

For signed spin \(s\) let \(L=\ell(\ell+1)\), or \(j(j+1)\) for a spinor. The common radial identity to be obtained is
\[
 \boxed{
 \Delta R_s''+(s+1)\Delta'R_s'
 +\left[-{q^2 r^4\over\Delta}
     +{s q r^2\Delta'\over\Delta}-4sqr-L+s(s+1)\right]R_s=0.}       \tag{3}
\]
The two radial derivatives are \(\Delta^{-s}(\Delta^{s+1}R_s')'\). Equivalently after setting \(q=-iw\), the numerator of the first two potential terms is \(w^2r^4-2isw r^2(r-1/2)\). The \(s=\pm2\) cases are the Schwarzschild extreme curvature equations.

For the scalar take \(R_0=u/r\). Multiplying its unscaled radial equation by \(r^2\) gives (3). For the spinor take \(R_{-1/2}=F,\ R_{+1/2}=G/\sqrt\Delta\). The first-order equations read
\[
 (\partial_r+q/f)F=\kappa R_{+1/2},\qquad
 (\partial_r-q/f)(\sqrt\Delta\,R_{+1/2})=\kappa F/\sqrt\Delta .
\]
Eliminating \(R_{+1/2}\) gives \(\sqrt\Delta(\partial_r-q/f)\sqrt\Delta(\partial_r+q/f)F=\kappa^2F\). Its linear term in \(q\) is \(q(2r-r^2\Delta'/(2\Delta))\), and \(\kappa^2=L+1/4\). Reversing the elimination adds \(\Delta''/2=1\) to the constant part and reverses the linear term in \(q\), giving the two signs of (3).

For the integer-spin extreme fields use a null tetrad in \(t,r,z,\phi\)
\[
 l=(1/f,1,0,0),\qquad n=(1,-f,0,0)/2,\qquad
 m=(0,0,-b,i)/(r\sqrt{2b}),\qquad \bar m=m^* .
\]
It has \(l\cdot n=-1,\ m\cdot\bar m=1\). For the odd Maxwell potential the extreme contractions \(F(l,m)\) and \(r^2 F(n,\bar m)\) after removing angular factors and constant normalizations are
\[
 R_1=(qu+Du)/(fr),\qquad R_{-1}=r(qu-Du).
\]
The dual just multiplies each extreme contraction by a constant phase, as follows by evaluating the volume form on this tetrad. For gravity take \(\delta R(l,m,l,m)\) and \(r^4\delta R(n,\bar m,n,\bar m)\). On shell Ricci vanishes, so these are the extreme Weyl variations up to sign convention. Single-slot variations of the tetrad do not contribute. The background mixed curvature is \(-r\nabla_a\nabla_b r\,\Omega_{AB}\), with \(\nabla_a\nabla_b r=f' g_{ab}/2\) on the base, and the curvature has no components with an odd number of angular slots. A single-slot replacement leaves either a null angular contraction, a null base contraction or an odd number of angular indices. This reasoning also makes the contraction insensitive to an infinitesimal coordinate gauge shift by differentiating the identically zero background extreme component.

Use the angular factor \(bY_{zz}=2zY_z-LY\) for the gravitational contractions. The lowered curvature variation is
\(\delta R_{ijkl}=g_i T^i{}_{jkl}+\sum_u h_{iu} R^u{}_{jkl}\) (no sum on \(i\)). Contracting the formulas above, the even and odd radial coefficients respectively are
\[
 \begin{split}
 R^{\rm even}_{2}&=-{H+B\over2\Delta},&
 R^{\rm even}_{-2}&=-{\Delta(H-B)\over8},\\
 E_t&=qr^2(p+t f h)+(r-1)^2 h'+t(\Delta p'-p),\quad t=\pm1,\\
 R^{\rm odd}_2&=-{i E_{+1}\over2\Delta^2},&
 R^{\rm odd}_{-2}&={i E_{-1}\over8}.
 \end{split}
\]
The symbol \(t\) in \(E_t\) here labels a sign. Rotating the zonal calculation induces precisely the dyad phases in the angular factors. The radial maps are unchanged.

For explicit elimination, write \(R=a u+c Du\) for the relevant master \(u\). Use \(u=Q\) or \(Z\) and their reconstruction formulas to replace \(p,h,H,B\). For \(v=(a,c)\) define
\[
 \mathcal P v=\left(a'+{q^2+V\over f}c,\ c'+{a\over f}\right).
\]
Then \((R,R')^T\) is obtained from \((u,Du)^T\) by the matrix with rows \(v,\mathcal P v\). The coefficients of \(R'\) and \(R\) in \(R''\) are the determinant ratios
\[
 {\det(v,\mathcal P^2v)\over\det(v,\mathcal P v)}
   ={-(s+1)\Delta'\over\Delta},\qquad
 {\det(\mathcal P^2v,\mathcal P v)\over\det(v,\mathcal P v)}
   ={q^2r^4-sqr^2\Delta'\over\Delta^2}
       +{4sqr+L-s(s+1)\over\Delta}.
\]
For the first identity one may simply log-differentiate the determinant, since the master system has trace zero. The second follows by substituting the displayed radial maps into \(\mathcal P\) twice. To detail the algebra, the Maxwell row has \(v=(q,1)/(fr)\) or \(r(q,-1)\). For parity odd use \(h=rQ/f,\ p=(fQ+rDQ)/q\), then replace \(h',p'\) by the first two Ricci equations. For parity even use \(K=g_Z Z+DZ,\ B=q(r^2K-JZ)/(r-1)\) and solve (2) for \(H\). On collecting powers of \(q\), the numerator of the second ratio after multiplication by \(\Delta^2/\det(v,\mathcal P v)\) has coefficients
\[
 \big((L-s(s+1))\Delta,\ 4sr\Delta-sr^2\Delta',\ r^4\big)
\]
in degrees \(0,1,2\), with no higher terms. Equivalently the [script](fields/derive.py) directly checks the vanishing residual in (3) and the determinants in the independent coordinates \((h,p)\) and \((K,B)\), dividing by the determinant of their map to \((u,Du)\).

In detail the determinants \(\det(v,\mathcal P v)\), each **divided** by \(\Delta^{-s-1}\), are
\[
 \begin{array}{c|c}
 |s|=1&-L\\
 |s|=2,\ {\rm odd}&-d_s[L(L-2)-3sq]/(4q^2)\\
 |s|=2,\ {\rm even}&d_s[L(L-2)+3sq]/16
 \end{array}
 \qquad d_2=1,\quad d_{-2}=1/16 .
\]
They never vanish for the indicated real positive frequencies and radiative harmonics. This proves (3) and equivalence in each parity separately. The signed equations describe the same physical channels. Squaring an unnormalized amplitude of an extreme component need not give an energy transmission probability.

## Scattering data and state count

All real potentials used above are integrable in \(x\) at both ends. At the left they decay as \(O(e^{x/2})\) or faster and at the right as \(O(r^{-2})\) or faster. At fixed \(w>0\), the outgoing solution \(u_+=e^{iwx}h_+\) at the right is fixed by
\[
 h_+(x)=1+\int_x^\infty {e^{2iw(t-x)}-1\over 2iw}V(t)h_+(t)\,dt .
\]
This follows by integrating the stripped equation twice. The \(n\)-fold iterated term is bounded by \((\|V\|_1/w)^n/n!\) by ordering the integration variables. This gives existence, uniqueness among solutions with outgoing field and derivative limits, and convergence after one derivative since the differentiated kernel is bounded by one. Reflection gives the left solution \(u_-\sim e^{-iwx}\). At the right write \(u_-=A_{\rm in}\bar u_++B_{\rm out}u_+\). Constancy of \(\operatorname{Im}\bar u Du\) gives \(|A_{\rm in}|^2-|B_{\rm out}|^2=1\), so
\[
 \Gamma={1\over |A_{\rm in}|^2}
       ={4w^2\over|u_-Du_+ - u_+Du_-|^2}\in(0,1].
\]
The Wronskian evaluated at the left gives the same incident coefficient for the opposite experiment. The current calculations justify using these probabilities for each field.

| Field in the massless model | Angular index | Independent outgoing channels per index |
|---|---|---:|
| Real scalar | \(\ell=0,1,\ldots\) | \(2\ell+1\) |
| One Weyl flavor including antiparticle | \(j=1/2,3/2,\ldots\) | \(2(2j+1)\) |
| One Dirac flavor including antiparticles | \(j=1/2,3/2,\ldots\) | \(4(2j+1)\) |
| Photon | \(\ell=1,2,\ldots\) | \(2(2\ell+1)\) |
| Graviton | \(\ell=2,3,\ldots\) | \(2(2\ell+1)\) |

These free-field multiplicities carry no assumption that a particular black hole is hot enough to emit any given massive particle. The graviton is an additional gravitational field outside the particle Standard Model.
