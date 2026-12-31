# Type I jets, static metrics and Schwarzschild waves

## 1. Which generic statement follows?

Use the bundle of formal metric four-jets satisfying the vacuum equation and its first two prolongations, with a choice of Lorentz frame at the base point. Equivalently one can work in a normalized local slice and restore the coordinate data. In the spinor coordinates of [Torre, equations (6)–(9)](https://arxiv.org/pdf/gr-qc/9508005#page=3), the independent curvature variables are the Weyl spinor and its totally symmetrized first and second derivatives, together with the corresponding conjugates. The vacuum Bianchi and commutator relations supply the traces and antisymmetrizations. In particular the five complex Weyl components are free, and the higher curvature fibers are connected. This is a finite-order statement. No map from all such data to solutions on a fixed global spacetime is needed.

In a fixed frame the multiple-root locus of the binary quartic is a proper complex discriminant hypersurface. Its complement is connected (connect two points along a complex line avoiding finitely many roots) and dense. The extra derivative and coordinate variables preserve this conclusion on each frame component. An orientation change can also be handled by reflecting the witness. Label the four simple roots locally. For each of the six unordered pairs choose a nonvanishing quadratic representative \(f\). The Maxwell equations for \(A f\) determine a unique one-form \(\omega=d\log A\), since the coefficient matrix is the nonsingular spinor \(f_{AB}\) acting separately for each primed index. Changing \(f\) by a function changes \(\omega\) by an exact term. Thus \(d\omega\) is intrinsic and depends real analytically on the four-jet, including the derivatives of the roots.

Use any frame Euclidean norm and multiply over the three partitions the sum of the two squared closure norms in each partition. This real analytic function is invariant under relabeling. Local existence forces its vanishing. The Curzon calculation below gives a nonzero witness, so the zero set is nowhere dense by the identity principle. This proves an **open dense obstruction in the vacuum jet space**. A value of the Weyl spinor alone always factors over the complex numbers. The pointwise condition here is a differential test necessary for a local germ. There is no universal type I theorem here.

## 2. Static type I without random field specializations

In Weyl coordinates use
\[
 ds^2=-e^{2U}dt^2+e^{-2U}\{e^{2k}(dR^2+dZ^2)+R^2d\phi^2\}.
\]
Curzon has \(U=-1/s,\ k=-R^2/(2s^4),\ s^2=R^2+Z^2\). For Zipoy–Voorhees set
\[
 x=(\sqrt{R^2+(Z-1)^2}+\sqrt{R^2+(Z+1)^2})/2,\quad y=Z/x,
 \quad U=\tfrac{\delta}2\log\frac{x-1}{x+1},\quad
 k=\tfrac{\delta^2}2\log\frac{x^2-1}{x^2-y^2}.
\]
Positive scale parameters have been removed by a homothety. On \(R>0\) these satisfy the vacuum equations
\(U_{RR}+U_{ZZ}+U_R/R=0,\ k_R=R(U_R^2-U_Z^2),\ k_Z=2RU_RU_Z\).
The harmonic equation for the rod potential follows from \(\partial_x((x^2-1)U_x)=0\), with no \(y\) dependence. Substitution gives the stated quadratures. The script additionally tests the vacuum equations and their derivatives through order two at the witness.

The magnetic Weyl tensor vanishes by staticity. The electric endomorphism is the spatial Hessian of the lapse divided by the lapse, up to convention. Remove its common orthonormal scale. For \(C=k-U\) its meridional block and azimuthal entry are
\[
 E_{ij}=U_{ij}+U_iU_j-C_iU_j-C_jU_i+\delta_{ij}\nabla C\cdot\nabla U,\qquad
 E_{33}=U_R/R-|\nabla U|^2 .
\]
Under the self-dual three-vector identification the spinor product is the trace-free symmetrized outer product, up to a common scalar. For each shift \(\lambda_k\), factor the rank-two quadratic form \(E-\lambda_k I\). With the other indices \(i,j\) and orthonormal eigenvectors \(n_i,n_j\), its two projective factors are
\[
 n_i\ \pm\sqrt{(\lambda_k-\lambda_j)/(\lambda_i-\lambda_k)}\, n_j .
\]
They are non-null by distinctness. These are all three splittings since the removed trace must make the form singular. This construction uses derivatives of the eigenvectors, including away from the equatorial plane.

**Maxwell test.** Conformally divide the metric by the lapse squared. The optical spatial metric is \(A^2(dR^2+dZ^2+H^2d\phi^2)\), \(A=e^{k-2U}\), \(H=R e^{-k}\). Constant rescalings of \(t,\phi\) set \(A=H=1\) at the witness. Drop the overall scale of the line and write the spatial one-form as \(\alpha=p\,dR+q\,dZ+lH\,d\phi\). A self-dual representative is \(dt\wedge\alpha+i *_3\alpha\) up to the orientation sign. In the frame of the metric with \(A\) removed, set
\[
 C=\big((Hl)_Z/H,-(Hl)_R/H,q_R-p_Z\big),\quad
 D=((AHp)_R+(AHq)_Z)/(AH),\quad f=(p,q,l).
\]
Closure after multiplication by an arbitrary spacetime-dependent amplitude is equivalent to
\(V\cdot f=-D,\ C+V\times f=\chi A f\), where \(V=(\omega_R,\omega_Z,\omega_\phi/H)\), \(\chi=i\omega_t\) for the stated sign. Consequently
\[
 V=(-Df-f\times C)/(f\cdot f),\quad \chi=C\cdot f/(A f\cdot f).
\]
Dot products here are complex bilinear. In particular no symmetry assumption on the unknown Maxwell amplitude enters. Test
\(\chi_R,\chi_Z,(HV_3)_R,(HV_3)_Z,\partial_R V_2-\partial_Z V_1\).
The exact results below give one entry for one sign in each shift, up to sign. Both signs and all entries are in [static.log](logs/static.log).

| \(R=12/5,\ Z=0\) | shift 2, meridional curl | shift 0, \(\chi_R\) | shift 1, \(\chi_Z\) |
|---|---|---|---|
| Curzon | \(1444099375\sqrt{277}/503855403552\) | \(1101135509975 i\sqrt{83654}/5223972824027136\) | \(1651106375 i\sqrt{302}/261932050944\) |
| ZV 2 | \(30724375/313243866\) | \(9780425 i\sqrt{89}/452463362\) | \(4597750 i\sqrt{89}/226231681\) |
| ZV 3 | \(254603493125\sqrt{61}/15257169653544\) | \(1652944675 i\sqrt{9821}/24792900687009\) | \(1426043250 i\sqrt{161}/45160110541\) |

[static.py](src/static.py) evaluates true exponentials through logarithmic derivatives. Arbitrary constants for transcendental functions in a prime field would need a separate justification. ZV 1 has a repeated eigenvalue and is rejected as a type I input. [balls.cpp](src/balls.cpp) independently propagates the rational two-jets of the electric entries and \(A,H\) in [metrics.tsv](src/metrics.tsv), checks the Maxwell solve through first derivatives, and compares squared defects to these exact values.

For each metric the witness excludes every open copy on the connected analytic exterior. To see the continuation step even across possible degeneracies, take an affine spinor chart with finite roots at the witness. Contract \(d\omega\) against a fixed generic two-vector in the analytic frame, chosen to detect all six lines there. Each contraction is rational in the roots and metric jets by implicit differentiation of the quartic and inversion of the Maxwell system. The product over the six pairs is symmetric, hence rational in the coefficients and jets. Clear denominators nonzero at the witness (including the discriminant and leading coefficient). The resulting analytic numerator cannot vanish on an open set. The excluded denominator loci likewise have empty interior. This step does not continue a particular choice of labeled roots through a collision.

## 3. Linearized Schwarzschild, precise assertion

Let the background have mass \(M>0\) and areal radius \(R\). Write \(\epsilon=\lambda^2\). Require a regular lift through order \(\lambda^2\) with nonvanishing leading product, smooth coefficients and Maxwell equations on the perturbed metric. The metric starts at order \(\lambda^2\), with vacuum equations through that order. There is **no such lift** on a region where at least one first-order extreme Weyl variation is nonzero somewhere. The conclusion places no restriction on disjoint patches where both variations vanish. This covers arbitrary smooth spectra. It does not impose an expansion on a singular family of copies, or classify perturbations with both extremes zero.

Use a transverse dyad \(\Psi_1=\Psi_3=0\) through this order. The two infinitesimal rotations have nonzero diagonal coefficient \(3\Psi_2\), and the extreme first variations are unchanged. In the following equations \(p,e,E,P\) are the background GHP operators. Put \(r=\rho,\ t=\rho',\ X=\Psi_2\), so \(rt=-(1-2M/R)/(2R^2),\ X=-M/R^3\). On weight \((i,j)\) the six brackets in lexicographic direction order are
\[
 (r e,\ r E,\ -(i+j)X,\ (i-j)(rt+X),\ -t e,\ -t E).
\]
Furthermore \(pr=r^2,\ Pt=t^2,\ pt=Pr=rt-X,\ pX=3rX,\ PX=3tX\), with zero angular derivatives. The ratio \(X/(rt)=2M/(R-2M)\) varies on every open patch off the horizon. Finitely many exceptional radii can always be avoided.

### 3.1 Square background

Normalize both fields by \(X^{2/3}\) using the perturbed middle Weyl component, and constant factors. The background normalized components are \((0,1,0)\). At order \(\lambda\) take the deviations to be \(\pm(a,f,b)\). Indeed the sum of the extremes is zero by transversality, and the common middle deviation is constant by Maxwell, so can be removed. Set \((u,v,w,z)=(pf,ef,Ef,Pf)\). Maxwell gives
\[
 Ea=u,\quad Pa=v-ta,\quad pb=w-rb,\quad eb=z .
\]
At order \(\lambda^2\) the extreme Weyl variations are \(-3Xa^2/2,-3Xb^2/2\). Transversality forces the **mean** extreme field corrections \(af,bf\). The middle Bianchi equations give the logarithmic derivatives of \(X^{2/3}\) as \(2(\rho,\tau,\tau',\rho')\) through this order, since the omitted shear times extreme terms are higher order. Thus the mean middle correction minus \(f^2/2\) has gradient
\[
 (aw,az,bu,bv). \tag{5}
\]
In particular this one-form is closed. This extra equation simplifies the rank calculation.

At order \(\lambda^2\), \(3X\kappa^{(1)}=E\Psi_0^{(1)}\) and \(3X\sigma^{(1)}=(P-t)\Psi_0^{(1)}\) give \(\kappa^{(1)}=-au,\ \sigma^{(1)}=-av\). The linear Ricci equation \(p\sigma^{(1)}-e\kappa^{(1)}=2r\sigma^{(1)}+\Psi_0^{(1)}\) gives the first equation below. The \(p,e\) curl of (5), using \(pz=ew\) from \([p,e]b\), gives the second. Write \(A=pa-ra,\ B=ea\).
\[
 vA-uB=3Xa^2/2,\qquad zA-wB=0 . \tag{6}
\]
The primed equations interchange \(p,P\), \(e,E\), \(r,t\), \(a,b\), \(u,z\), \(v,w\).

**One extreme.** If \(a\ne0,\ b=0\) on a patch then \(w=z=0\). The two-extreme determinant argument requires \(w\ne0\) or \(z\ne0\), so cannot handle this case. Instead the brackets on \(f\) give \(Eu=Pu=Ev=0,\ Pv=tv\). Here \(E(pa)=p(Ea)-rEa=pu-ru\) and \(E(ra)=ru\). Hence \(EA=pu-2ru,\ EB=eu-2(rt+X)a\). Since \(Eu=0\) and \(u\) has weight \((1,1)\), \(E(pu)=E(eu)=0\), so \(E^2 A=0,\ E^2B=-2(rt+X)u\). Applying \(E^2\) to (6) gives \((2rt-X)u^2=0\). Thus \(u=0\) on a smaller patch. Now \(pv=rv,\ PA=-tA+(4X-2rt)a\). Applying \(P\) to \(vA=3Xa^2/2\) gives \(2Kv=-3Xta\) with \(K=2rt-X\). Differentiate again, using \(PK=2tK-3tX\). Subtracting three times \(t\) times the previous equation gives \(-3Xtv=0\), impossible. The other case is the primed calculation.

**Two extremes.** Shrink so \(ab\ne0\). Neither derivative pair can vanish on a patch by (6) and its prime. Cramer's rule gives \(L=uz-vw\ne0\). Put \(H=3Xab/(2L)\), \(Q=1+H\). The full derivatives of \(a,b\) are
\[
 (ra-Haw/b,-Haz/b,u,v-ta),\qquad (w-rb,z,-Hbu/a,tb-Hbv/a).
\]
[wave.py](src/wave.py) forms the six curls on each of \(df,da,db\) and (5), including the weight terms for \(a,b\). These are 24 linear equations on the 16 ordered derivatives of \(u,v,w,z\). The exact computation is specified below to make the treatment of singular pivots reproducible.

1. For \(z=0\) and \(2L+3Xab=0\) separately, append the equation and its four derivatives **before** eliminating any derivative variables. Clear denominators and adjoin an inverse for \(L\). Both ideals over \(\mathbb Q(X)\) contain 1 after the normalization below. These are tests of identically vanishing branches.
2. Else the 16 rows in [wave.log](logs/wave.log), in pivot order, have determinant
\[
 -27X^3a^6 b^3 z^2(3Xab+2L)^3/(64L^7).
\]
It remains nonzero even if \(v\) or \(w\) vanishes. The calculation in the rational function field therefore specializes by the adjugate formula. The unused row 6 forces
\(C=LQ(rz-tu)+2(2rt-X)(awz-buv)=0\).
Here is a compact specification of the derivative table used for prolongation. Set \(K=2rt-X\), and let a star exchange \(r,t\), \(a,b\), \(u,z\), \(v,w\). Put
\[
 A_0=2ru-4Huw/(bQ),\quad A_1=2a(rt+X-2Huz/(ab))/Q,\quad A_2=-4Hvz/(bQ),
\]
\[
 A_3=tv-\{2KH(az^2-bv^2)/(3Xab)+2(z^2/b+v^2/a)\}/Q,\quad
 A_4=(tu+rz)/2-2(wz/b+uv/a)/Q .
\]
In rows \(p,e,E,P\) and columns \(u,v,w,z\), the derivative matrix is
\[
 \begin{pmatrix}
 A_0&A_1+rv&A_3^*+rw&A_4\\
 A_1&A_2&A_4&A_3\\
 A_3^*&A_4&A_2^*&A_1^*\\
 A_4&A_3+tv&A_1^*+tw&A_0^*
 \end{pmatrix}.
\]
The script checks every entry against the solved derivatives modulo \(C\), with denominators only units on this patch. In particular
\[
 d_{\rm frame}H=H(3-H)(w/b,z/b,u/a,v/a).
\]
3. Append the four differentiated \(C\) equations, \(2LH=3Xab\), and all six brackets on \(u,v\) and their primes. The symbolic system now involves only \(H,u,v,w,z,X\) after normalization. With an inverse for \(QHzX(X-2)(X+1)\), Singular over **the rationals with variable \(X\)** gives the unit ideal. The two excluded constant values of the normalized \(X\) are harmless. No specialized sample of a background was used to infer a generic unit ideal.

In these polynomial tests one may set \(r=t=a=b=1\) **at the evaluation point after differentiation**. A common length scaling and boost set \(r,t\) to one, changing \(X\) to \(X/(rt)\). A constant common scaling of \(a,b,f\) and a spin rotation set \(a,b\) to one. Complexified scaling is legitimate here since the displayed system is homogeneous under these actions, with no conjugated unknown fields. In particular real \(r,t\) need not have the same sign. The normalized \(X\) ranges over an interval. A unit ideal over the rational function field excludes all but finitely many values after clearing a Bézout identity. Contrast this with evaluating at one rational point, which alone cannot do so.

### 3.2 Opposite null background fields

A local calculation removes the analytic continuation step entirely. Suppose \(\Psi_4^{(1)}\ne0\), and set \(Y=\Psi_4^{(1)}/(6X)\). Take the field starting with \((A,0,0)\). The other starts at the opposite extreme. In the transverse dyad both middle entries vanish through order \(\lambda^2\) by the invertible two-by-two algebraic system. The last entry of the first field is \(\lambda^2 AY\) through that order. The background gives \(EA=0,\ PA=tA\). At first metric order its Maxwell equations and the extreme Bianchi equations respectively give
\[
 \sigma'^{(1)}=pY+(p\log A-r)Y=2(pY+2rY),\qquad
 \kappa'^{(1)}=eY+(e\log A)Y=2eY .
\]
Thus \(W=Y/A\) has \(p\log W=-5r,\ eW=0\). Define \(G=p\log A,\ J=P\log W,\ g=G-3r,\ h=J-t\). Their weights follow from \(A:(2,0),\,W:(-6,0)\). The brackets give \(PG=rt+X,\ pJ=-5rt+11X,\ E(e\log A)=-2(rt+X)\). Insert these in
\(P\sigma'^{(1)}-E\kappa'^{(1)}=2t\sigma'^{(1)}+\Psi_4^{(1)}\). One obtains
\[
 gh=-3X,\quad Pg=F,\quad ph=3F,\quad pg=3rg+Fg^2/X,\qquad F=4X-2rt .
\]
The bracket on \(g\) forces \(pF-P(pg)+2Xg=0\). [null.py](src/null.py) eliminates \(g\) between its numerator and the numerator's \(p\)-derivative. At \(r=t=1,\ q=X/(rt)\) the resultant is
\[
16q^2(q+1)^2(87505q^7-276449q^6+382647q^5-283531q^4+
118316q^3-27744q^2+3328q-128).
\]
This nonzero polynomial cannot vanish on an interval. Priming gives the \(\Psi_0^{(1)}\ne0\) result. No angular cutoff, time Fourier transform, horizon boundary condition or analytic extension occurs.
