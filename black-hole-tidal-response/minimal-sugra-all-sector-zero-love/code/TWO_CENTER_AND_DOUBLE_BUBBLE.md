# Three response problems with different boundary data

## A neutral scalar on any finite smooth GH configuration

Write the metric as
\[
 -Z^{-2}(dt+k)^2+Z[V^{-1}(d\psi+A)^2+V\,d\mathbf x^2].
\]
The triangular coframe change has determinant one. The metric determinant is \(-(ZV)^2\). For covectors with no \(dt,d\psi\) components the inverse quadratic form is \(|\xi|^2/(ZV)\), irrespective of the shifts. Thus \(\sqrt{-g}\,g^{ij}=\delta^{ij}\) on the base, including by continuity across a regular ambipolar surface. This uses \(ZV>0\). No centres or charges occur in the differential operator.

At each smooth isolated fixed point a smooth invariant field is bounded. Project on a small sphere onto any harmonic. Its radial function is \(A r^\ell+B r^{-\ell-1}\), so \(|B|\le C r^{\ell+1}\) near zero and \(B=0\). Equivalently apply the removable singularity theorem. After extension there is an entire harmonic function on \(\mathbb R^3\). Subtract the prescribed regular solid harmonics, including any independently specified lower polynomial data. The remainder tends to zero, hence is zero by the maximum principle. This excludes every response coefficient, also off-diagonal ones. It requires the complete base with no extra boundaries. The numerical inverse-metric checks are illustrations. The proof is independent of \(N\) and of the distribution of centres.

## What the two-centre tide measures

Use the equal-charge truncation \(H=(V,K,L,N)\), where \(N\) is the fourth harmonic function. Define
\[
 Z=L+K^2/V,\quad \mu=N+3KL/(2V)+K^3/V^2,\quad
 I=VZ^3-V^2\mu^2=VL^3+\tfrac34 K^2L^2-2NK^3-3VKLN-V^2N^2 .
\]
The pairing is \(V_1N_2-N_1V_2+3(K_1L_2-L_1K_2)/2\).
The three-dimensional rotation equation is \(\star_3 d\omega=\langle H,dH\rangle\) up to orientation. Taking a divergence cancels the paired gradient terms by antisymmetry. Since \(\Delta(1/r_i)=-4\pi\delta_i\), the regular value at each pole pairs to zero with its residue. For two poles this gives
\[
 d\,\langle h_{\rm ext}(\mathbf x_1),\Gamma_1\rangle
 =\langle\Gamma_1,\Gamma_2\rangle ,
\]
together with the second equation. Opposite points on the axis sample the same even harmonic, so \(h_{\rm ext}=h(1+E r^2P_2)\) preserves integrability when the background does. This scales the asymptotic harmonics together, preserving their ratios in the applied field. It imposes a **supersymmetric gravitational and gauge tide**. No pure gravitational boundary problem has been solved. The field is a linear matching perturbation near \(E=0\). An unbounded applied polynomial does not define a global asymptotically flat solution at nonzero \(E\).

Assume a bound pair with nonzero pairing. Fix its orientation and midpoint, and take \(d\) at zero field. Then
\[
 d_E(1+E d_E^2/4)=d,\qquad d'_0=-d^3/4 .
\]
In the reduced four-dimensional frame \(g_{tt}=-I^{-1/2}\). The pole weights are \(m_i=D_{\Gamma_i}\log I(h)/4\), \(M=m_1+m_2\). The maximal angular degree at order \(r^{-j-1}\) in the isolated metric comes from the linear pole term because a product of two or more poles loses at least one degree. The midpoint coefficient is \(\widetilde M_2=M d^2/4\). The applied log metric amplitude is \(-2E\) by quartic homogeneity. Subtract the solution's **fixed-pole source contribution** when defining the displacement response. Then
\[
 {\cal K}_2=\partial_E\widetilde M_2=-M d^4/8,\qquad
 k_2^{\rm mid,shift}=\frac{{\cal K}_2}{2M^5}
 =-\frac1{16}(d/M)^4=-(\widetilde M_2/M^3)^2 .
\]
Common rescalings of the base lengths and mass cancel. For an even axial degree \(j\) the same argument gives \(-jM(d/2)^{2j}\). For a quadrupole direction \(w\) satisfying \(\langle w,\Gamma_1+\Gamma_2\rangle=0\), multiply \(k_2^{\rm mid,shift}\) by
\(4\langle w,\Gamma_1\rangle/[\langle h,\Gamma_1\rangle D_w\log I(h)]\) if the metric amplitude is nonzero. Off-axis \(m\ne0\) harmonics vanish on the axis and do not force a radial displacement. This does not fix free rotations or prove vanishing of every possible gravitational response.

### Two checks on interpretation

1. **Origin.** For the vanishing mass dipole condition and translation law see [Bena and Mayerson, PDF p. 8, eq. (2.7)](https://arxiv.org/pdf/2007.09152#page=8), with the multicentre weights in [eq. (4.15)](https://arxiv.org/pdf/2007.09152#page=16) after asymptotic normalization. Translating by \(\widetilde M_1/M=(m_1-m_2)d/(2M)\) gives the mass-centred quadrupole
   \[
   M_2^{\rm CM}=\widetilde M_2-\widetilde M_1^2/M
      =m_1m_2 d^2/M.
   \]
   Even for the same family of displaced poles the derivative of this intrinsic moment has the factor \(4m_1m_2/M^2\) relative to the midpoint derivative. Reapplying a pure quadrupolar polynomial about a new origin also changes the external data. The intrinsic squared-moment equality fails in general.
2. **Extraction.** Flat harmonic data allow a pole/source split. Nonlinear algebraic reconstruction of \(g_{tt}\) also dresses the source. [A direct series expansion](src/metric_tail.py) at \(t=2\) expands \(D_h I(H)/I(H)\) to order \(r^{-5}\), multiplies by \(P_2/4\) and projects onto \(P_2\). In the stated base units this adds \(-11906101996/23391459\) to the displacement term \(-4/117\) in the normalized log metric \(r^{-3}\) coefficient. This explicitly rules out identifying the raw coefficient with the displacement without a subtraction. The raw coefficient itself is not proposed as an invariant Love number.

### Smooth example

For \(\Gamma_{1,2}=(\pm1,1,\mp1,1/2)\) and \(h=(1,t,1/3,-t/2-t^3)\), \(t>1\), the pairing is 4 and \(\langle h,\Gamma_1\rangle=t(t^2-1)\). Hence
\[
 d=\frac4{t(t^2-1)},\quad m_{1,2}=\frac{9t\mp(3t^2+4)}{2(3t^2+1)},\quad
 d/M=\frac{4(3t^2+1)}{9t^2(t^2-1)} .
\]
At \(t=2\), \(m_1=1/13,\ m_2=17/13,\ d/M=13/27\) and \(k_2^{\rm mid,shift}=-28561/8503056\). The intrinsic moment is only \(17/81\) of the midpoint moment. This is a counterexample within the proposed family.

The GH residues are unit charges for period \(4\pi\). Their \(L,N\) residues cancel the local \(Z,\mu\) poles. [bw.py](src/bw.py) also checks \(\mu_i=0\) and finite \(Z_i\) for any positive displaced separation obeying the cubic, using only the regular value at each pole. In prolate coordinates \(r_{1,2}=d(x\mp y)/2\) the isolated rotation potential is
\[
 \omega_\phi=2t(t^2-1)(1-y^2)(x-1)/(x^2-y^2)
\]
up to orientation. Both first-order equations hold exactly. It vanishes on the axis segments. For \(ZV\) and \((I\rho^2-\omega_\phi^2)/[(x-1)(1-y^2)]\), substitute \(x=1+X,t=1+T,y=\pm Y/(1+Y)\) and clear the positive \(1+Y\) powers. The numerator and denominator separately have nonnegative coefficients and a positive term independent of \(X,Y\) for \(T>0\), as checked in [the positivity log](logs/bw.log). This proves the usual spacelike-circle inequalities off axis for the isolated geometry. No global finite-tide causality inference is made.

## Equal adjacent rods in six dimensions

Use the neutral sector of the [Bah–Heidmann Weyl construction](https://arxiv.org/abs/2106.05118), also discussed for longer chains in [§2.5 of Bubble Bag End](https://arxiv.org/pdf/2107.13551#page=16). Set the rod length \(a=1\) initially. Use Weyl positions \(-1,0,1\), \(z=xy,\ \rho^2=(x^2-1)(1-y^2)\), \(S=\sqrt{x^2+y^2-1}\) and \(Y=1-y^2\). The distances are \(x+y,S,x-y\). The neutral metric has time coefficient \(-1\), circle coefficients
\[
 W_{\pm}=\frac{x\pm y+S-1}{x\pm y+S+1},\quad
 g_{\phi\phi}=\rho^2/(W_+W_-),\quad
 e^{2\nu}=\frac{(x+1)^2}{x^2-y^2}\frac{x+S}{2S}
\]
multiplying the Weyl plane in the last expression. Each rod potential is a difference of logarithms of endpoint functions divided by two, hence axisymmetric harmonic off the rods. Writing \(U_i\) for the three log radii, [the Weyl check](src/weyl_verify.py) verifies both
\(\nu_\rho=-1/(2\rho)+\rho\sum(U_{i,\rho}^2-U_{i,z}^2)/2,\ \nu_z=\rho\sum U_{i,\rho}U_{i,z}\).
The outer axes have unit surface slope and both inner rods have squared slope \(1/8\), giving smooth independent periods \(2\pi\sqrt8\,a\). The shrinking cycles at each junction are primitive and independent. Reduction gives \(-g_{tt}^{(4)}=\sqrt{W_+W_-}=\sqrt{(x-1)/(x+1)}\), so \(M=a/2\).

The volume density on the Weyl plane is \(\rho e^{2\nu}\). For a static neutral scalar independent of the two internal circles, the \(e^{im\phi}\) equation is
\[
 {\cal L}\Phi=\partial_x[(x^2-1)\Phi_x]+\partial_y[Y\Phi_y]-
 \frac{m^2}{2Y}(1+x/S)\Phi=0 .
\]
At \(m=0\) the same Weyl cancellation gives flat axisymmetric Laplace for a regular neutral chain. Smoothness excludes the logarithmic line sources on rods. For general \(m\), take a unit growing angular mode and remove other independent growing data. \(K\) is its diagonal \(x^{-\ell-1}\) coefficient. The source expansion has steps of two in \(1/x\), while the response is an odd relative power. The equal-rod reflection fixes the angular parity. For \(\ell=2\), \(k_2=16K\).

| \((\ell,\lvert m\rvert)\) | Certified \(K\) or outward interval |
|---|---:|
| (1,1) | [0.01703333066860595338, 0.01703333066860595340] |
| (2,0) | 0 |
| (2,1) | [−0.001453499595904306970, −0.001453499595904306969] |
| (2,2) | 0 |
| (3,0) | 0 |
| (3,1) | [0.000417385873697497228, 0.000417385873697497230] |
| (3,2) | 0 |
| (3,3) | [0.00009015534871865940142, 0.00009015534871865940147] |
| (4,2) | 0 |
| (4,4) | 0 |

The exact even modes and the variational bound for the odd ones are detailed in [PROOF.md](PROOF.md). This establishes the pattern for these ten modes. No induction to every \((\ell,m)\), charged rods, unequal rods or gravitational perturbations is assumed.
