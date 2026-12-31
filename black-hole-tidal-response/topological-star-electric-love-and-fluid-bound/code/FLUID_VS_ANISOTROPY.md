# Four-dimensional matter assumptions and static tides

## Isotropic electric theorem

Consider a nonempty regular TOV star with finite radius \(R\), positive finite central density, positive lapse, \(2m<r\), vacuum Schwarzschild exterior and no surface stress layer. Take isotropic barotropic matter with \(\rho\ge p\ge0\), \(i=d\rho/dp\ge0\), piecewise regular with the usual regular central solution. Allow finitely many downward density jumps, each finite and subject to the equilibrium matching condition below. Use \(G=c=1\). Then
\[
 0<k_2^E<\infty .
\]
If also \(i\ge1\) on smooth matter intervals (equivalently \(0<c_s^2=dp/d\rho\le1\) where the derivative is finite and invertible), then
\[
 \boxed{k_2^E\ \ge\ {81\over37120}C^5,\qquad
 \Lambda={2k_2^E\over3C^5}\ \ge\ {27\over18560}},\qquad C=M/R .
\]

### Equations from the constraints

Use \(\dot{}=r\partial_r,\ x=m/r,\ h=1-2x,\ D=4\pi r^2\rho,\ P=4\pi r^2p,\ u=x+P,\ \zeta=\sqrt{-g_{tt}}\). Then
\[
 \dot x=D-x,\quad\dot P=2P-(D+P)u/h,\quad
 \dot D=2D-i(D+P)u/h,\quad \dot\zeta/\zeta=u/h.
\]
Use fractional metric perturbations \((-H,H,K,K)P_2(\cos\theta)\). The mixed angular constraint and radial Einstein equation with \(\delta p=(\rho+p)H/2\) from angular force balance give
\[
 \dot K=\dot H+2uH/h,\qquad
 2K=u\dot H+(2u^2/h+2+2x-D-P)H.
\]
[matter.py](matter.py) computes the mixed Einstein tensor before imposing constitutive assumptions. [fluid.py](fluid.py) differentiates the second relation and eliminates the first. The resulting operator is
\[
 \mathcal L H=\ddot H+F\dot H+B H,\quad
 F=(1+P-D)/h,\quad
 B=[5D+9P+i(D+P)-6]/h-4u^2/h^2.
\]
Write \(y=\dot H/H,\ Y=2(1-x)/h\). Across a density jump, including at the surface, \([y]=[D]/u\) with outer minus inner differences. This follows by continuity of \(H,K,u\) in the constraint, or by integrating the compressibility term. All exterior comparisons use the outer value.

### A node cannot hide a pole

Density decreases outward, so \(P\le D\le3x\). Let \(\phi=u/(r\sqrt h)\) and \(v=\dot\phi/\phi=(D+P-2x)/u-u/h\). The compressibility cancels and
\[
 -h^2\mathcal L\phi/\phi=
 3(3x-D)h+16P(x-P/3)+13(x-1/2)^2+
 (25/3)(P-3/10)^2>0.
\]
The regular \(H\) starts positive like \(r^2\), while \(\phi\) starts like \(r\). Until a first node,
\((y-v)^{\cdot}+(y+v+F)(y-v)=-\mathcal L\phi/\phi>0\).
The difference has no jumps. Thus \(H/\phi\) stays positive and increasing and there is no first node. The same proof holds in vacuum where \(v\to-2\). It excludes the pure decaying solution with limiting slope \(-3\) and a negative growing amplitude.

### Local pressure estimate and sign

Set \(W=\sqrt h\,\zeta'/r\). The background equations give \(\dot W=\zeta(D-3x)/(r^2\sqrt h)\le0\).
For \(a\le r\), \(m(a)/a^3\ge m(r)/r^3\), hence
\[
 \zeta(r)>W(r)\int_0^r {a\,da\over\sqrt{1-2x(r)a^2/r^2}}
 ={W(r)r^2\over 1+\sqrt h}.
\]
Thus \(u<\sqrt h(1+\sqrt h)\), \(P<(1+\sqrt h)(3\sqrt h-1)/2\), \(x<4/9\), and \(16-36x-4P>4\sqrt h(3\sqrt h-1)>0\).
For \(d=Y-y\), direct substitution yields
\[
 \dot d=S-Ad+d^2,\quad A=(5-4x+P-D)/h,
\]
\[
 h^2 S=(D-P)(5-8x)+P(16-36x-4P)+h(D+P)i.
\]
It is strictly positive in matter. Use the integrating factor for \(\dot d+(A-d)d=S\), behaving like \(r^5\) at the center. Jumps increase \(d\), so \(d(R^+)>0\).

### Lower bound by comparison with a function of compactness

Under causality, \(S\ge2D/h\) since \(5-8x\ge h\). Define \(f(x)=(81/3712)x^5/h^3\). Then
\[
 xf'=(5-4x)f/h\ge Af,\qquad
 hf'=(81/3712)(x^4/h^2)(2+3/h)\le2
\]
using \(x\le4/9\). Consequently
\[
 (d-f)^{\cdot}+A(d-f)= S-Df'+xf'-Af+d^2\ge0 .
\]
The same center and jump argument gives \(d(R^+)\ge f(C)\). This avoids replacing \(A\) by its worst value over the entire star.

### Exterior normalization

Use the growing solution \(g=r^2 h\) and the positive decaying solution \(gI\), where \(I(r)=\int_r^\infty d\xi/[\xi^2 h(\xi)g(\xi)^2]\). Reduction of order gives \(gI\sim1/(5r^3)\). Write \(H=g(a+bI)\). We established \(a>0,\ a+bI>0\). At the surface \(b=d R^5 h^3(a+bI)>0\). Hence \(k_2^E=b/(10a R^5)\ge d h^3/10\) in the usual normalization, proving both statements.

## Two exact zeros with different observables

**Scalar on anisotropic matter.** Set \(R=1,\ x=Cr^2,\ D=3x,\ P=D\lambda C(1-r^2)\). The scalar equation is \(h\ddot H+(1-3x+P)\dot H-6H=0\). The pure growing Schwarzschild slope is \(6(1-x)/(3-6x+2x^2)\). Its surface subtraction from \(y\) has leading term \(C^2(14-12\lambda)/63\). Indeed the order-two source is \(2C^2[(1+3\lambda)r^4-3\lambda r^2]\) with center integrating factor \(r^5\). The simple root continues from \(7/6\). At \(C=.1\) the certified root lies in
\(1.4108988662557446455<\lambda_*<1.4108988662557446460\).
On this bracket \(p_r/\rho<.142\) and
\[
 p_t/\rho=\lambda C(1-2r^2)+(1+p_r/\rho)(x+P)/(2h).
\]
Its absolute value is less than .245 by the triangle inequality. At the inner side of the surface \(p_t/\rho=1/16-\lambda_*/10<0\), so there is tangential tension. The density jumps to zero. The center is regular, \(p_r(1)=0\), and the dominant and null energy conditions hold. This example tests a scalar.

**Stationary magnetic fluid.** Put \(h_{t\phi}=w S_\phi\) and \(\delta u_\phi=(1+\theta)w S_\phi/(2\zeta)\). These stationary toroidal currents solve the linear Euler and continuity equations because the background is static and the angular vector is divergence free. The axial Einstein equation derived in [fluid.py](fluid.py) is
\[
 h r^2 w''-(D+P)\dot w-[6-4x+2\theta(D+P)]w=0.
\]
For \(x<3/8,\ -1\le\theta\le1\) the bracket is at least \(6-16x>0\). The regular solution starts as \(r^3\) and stays positive and increasing. Subtract the pure growing slope \(Y_B=(3-4x)/h\) from \(\dot w/w\). The integrating-factor source times \(h^2\) is
\(P-D+2(\theta+1)h(D+P)\).
At \(\theta=-1\) the source is nonpositive, strictly negative wherever \(D>P\). At \(\theta=1\) it is strictly positive in matter. Require \(D>P\) on a set of positive radial measure for strict integrated signs. Continuity gives a zero, with strict monotonicity from subtracting the equations at two distinct \(\theta\). For uniform density \(p/\rho=(\sqrt h-a)/(3a-\sqrt h),\ a=\sqrt{1-2C}\), the root tends to \(-1/2\) at weak field. At \(C=.15\) this matter has \(p/\rho<.11\) and
\(-.36937022514645821548<\theta_*<-.36937022514645821502\).
Uniform density is the incompressible idealization, outside the causal barotrope hypothesis. The zero concerns a stationary axial metric and a selected current. It does not impose a fluid at rest. The adiabatic irrotational response uses \(\theta=-1\).

[roots.py](roots.py) brackets both roots by opposite strict signs with Arb. It factors off \(r^2\) or \(r^3\) and uses \(r^2\) or \(1-\sqrt h\) as expansion variable. For a monomial of degree \(n\), let the cleared operator have shift coefficients \(B_jn^2+L_jn+A_j\). After \(N=210\), the program checks
\(\sum_{j>0}R_0^j(|B_j|+|L_j|/N+|A_j|/N^2)<B_0\)
using radii 2 and 1/4. The diagonal is at least \(B_0 n^2\), giving a weighted coefficient bound by induction. Both the geometric tail and its Euler derivative are enclosed. Positivity of the regular scalar follows by the same first-stationary-point argument as for the axial solution. A zero of the slope difference therefore matches a nonzero pure growing solution exactly.

## Additional gravitational electric example with prescribed stress response

This is an inverse construction for a broader class of anisotropic stresses. Fix the area-coordinate background, \(R=1,\ C=1/10,\ x=Cr^2,\ h=1-2x\), and \(\zeta^2=(1-2C)^{3/2}/\sqrt h\). The mixed background Einstein tensor gives \(8\pi\rho=6C,\ p_r=0,\ p_t/\rho=x/(2h)\le1/16\). Define
\[
 b=-3C/(1-2C),\quad e=18-24C-2b,\quad
 H_*=r^2h[1+b(1-r^2)+e(1-r^2)^2],\qquad
 K_*=H_*+\int_0^r 2Ca H_*(a)/h(a)\,da .
\]
The bracket is positive by completing the square. In the static quadrupole gauge above impose diagonal stress with equal tangential eigenvalues and the following linear radial pressure law, with the angular harmonic suppressed,
\[
 8\pi\delta p_r=\chi(r)H,\qquad
 \chi=C\dot H_*/H_*+2C+2C^2r^2/h-2(K_*-H_*)/(r^2 H_*).
\]
This fixes a radial function once and for all, with \(\chi(0)=3C\). Density and transverse pressure perturbations follow from the remaining Einstein components and conservation follows from Bianchi. It is an engineered static law in a specified gauge. No microscopic material, propagation speed or dynamical stability is assumed.

Indeed with \(Z=(K-H)/r^2\) the off-diagonal and pressure equations become
\[
 C\dot H=(\chi-2C-2C^2r^2/h)H+2Z,\qquad
 \dot Z=2CH/h-2Z .
\]
The central indicial equation is \((n-1)(n+2)-4=0\), with roots \(2,-3\). The exhibited regular solution spans the regular branch. \(H_*,K_*=O(r^2)\) and their difference is \(O(r^4)\), ensuring Cartesian smoothness. At the fixed surface both functions and first derivatives agree with the exact vacuum pair \(r(r-2C),r^2-2C^2\). The first and second fundamental forms agree and the radial traction vanishes. The exterior has no decaying tidal amplitude, so \(k_2^E=0\).

[The direct mixed-tensor computation](logs/matter.log) verifies vacuum, matching, angular isotropy, the central orders and component bounds. At unit perturbation amplitude every \(8\pi\delta T^\mu{}_\nu\) is bounded by 2000, using polynomial coefficient sums and positive denominator bounds. Thus even the linearized stress at amplitude \(10^{-4}\) has density at least .4 and pressure magnitudes at most .2375 in these units. These component bounds concern the mixed tensor truncated at linear order inside the star. The background density and tangential pressure jump to vacuum at the boundary. Strict DEC in the matter implies NEC. The example establishes freedom under energy inequalities alone. It does not assert such a zero for a fixed causal elastic equation of state.

