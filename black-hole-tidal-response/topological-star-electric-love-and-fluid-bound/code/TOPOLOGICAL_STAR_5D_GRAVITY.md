# The complete static electric sector in five dimensions

## Statement and convention

Let \(b=r_B>s=r_S>0\). Consider the two-derivative theory \(R-kF_{\mu\nu}F^{\mu\nu}\) without a Chern–Simons term. For each integer \(\ell\ge2\) take the time independent, circle independent linear perturbations of the smooth, nonrotating star. In the sector even under both Killing-coordinate reflections, the entire \(3\times3\) response matrix is zero. This includes the gravitational electric experiment with the other two applied sources set to zero. The response is the coefficient of the independent asymptotically decaying branch, separated before taking the integer-degree limit. The calculation does not require dynamical stability.

Write \(f_S=1-s/r,\ f_B=1-b/r\). The metric and flux are
\[
 -f_Sdt^2+f_Bdy^2+(f_S f_B)^{-1}dr^2+r^2d\Omega^2,\quad
 F=P\sin\theta\,d\theta\wedge d\phi,\qquad kP^2=3sb/4 .
\]
The smooth fundamental circle has period \(4\pi b/\sqrt{1-s/b}\). Set \(\kappa=(b-s)/2,\ x=(2r-s-b)/(b-s),\ X=(b+s)/(b-s)>1\). Below, lengths are in units of \(\kappa\), \(r=x+X,\ D=x^2-1,\ H=X^2-1\). Absorb \(P\) in the potential so \(F_{c\phi}=-1,\ c=\cos\theta,\ k=3H/4\). Restoring units or \(P\) makes only constant changes to the bases.

## Direct reconstruction

Use \(L=\ell(\ell+1),\ Y=P_\ell(c),\ J=1-c^2\). Define \(a,b_y\) by \(g_{tt}=-e^{2a},\ g_{yy}=e^{2b_y}\), and \(\sigma=a+b_y,\ d=a-b_y\). The variables \((d_1,\sigma_1,K,A)\) specify the **fractional** diagonal metric perturbations, in order \(t,y,x,c,\phi\), and the covariant potential
\[
 Y(\sigma_1+d_1,\ \sigma_1-d_1,\ -2\sigma_1,\ 2K-2\sigma_1,\ 2K-2\sigma_1),
 \qquad \delta A_\phi=A J Y_c.
\]
Let \(p=P_\ell(x),\ q=p',\ U=Lp-2xq=Dp''\). The following are three independent solutions.

| Mode | \(d_1\) | \(r\sigma_1\) | \(K\) | \(A\) |
|---|---:|---:|---:|---:|
| Flat normal | \(-3p\) | \(-(Xx+1)p\) | 0 | \(-Dq/L\) |
| Curved normal | 0 | \(HDq\) | 0 | \((Xx+1)p-XDq/L\) |
| Tangent | \(U\) | \(-(Xx+1)U\) | \(2q\) | \(-(DU'-4q)/L\) |

All entries displayed are polynomials over the rationals in \(x,X\) at fixed integer degree. The original metric components contain the stated background factors and \(1/r\). For the four explicit tests use
\[
 p_2=(3x^2-1)/2,\quad p_3=(5x^3-3x)/2,\quad
 p_4=(35x^4-30x^2+3)/8,\quad p_5=(63x^5-70x^3+15x)/8.
\]
[Every expanded row](logs/electric.log) is accompanied by a direct residual test. For instance the quadrupolar tangent row is \((3D,-3(Xx+1)D,6x,-x(x^2-3))\) in the table's variables.

### Tensor check independent of the dimensional reduction

[The tensor program](tensor.py) builds the background Christoffels and varies them in a coordinate basis using
\[
 2\delta\Gamma^a_{bc}=g^{ad}
 (\partial_b h_{dc}+\partial_c h_{db}-\partial_d h_{bc}-2h_{de}\Gamma^e_{bc}).
\]
It differentiates both products in the Ricci tensor. The trace-reversed source is \(2k(F_{\mu\rho}F_\nu{}^\rho-g_{\mu\nu}F^2/6)\). Both inverse metrics and the determinant in \(\partial_\mu(\sqrt{|g|} F^{\mu\nu})\) are varied. All 25 ordered Einstein entries and five Maxwell divergences vanish first on the background, then at linear order for each row. The symbolic run eliminates only derivatives following from
\[
 (Dp')'=Lp,\qquad (JY_c)_c=-LY.
\]
No special value of \(X\) or \(L\) is inserted. The twelve extra substitutions use explicit polynomials. No radial derivative rules are supplied and the angular substitutions have no unevaluated harmonic derivatives to act on. Rotational invariance and linearity generate the entire angular representation from the axisymmetric harmonic. In particular this is a coupled metric and flux test, including the circle radius. Here \(P_\ell(c)\) selects azimuthal number zero for computation. Its rotations span the degree-\(\ell\) scalar harmonics, and their covariant gradients, curls and trace-free second derivatives transform equivariantly. No axisymmetry restriction survives. The background monopole is invariant under proper rotations up to a change of potential gauge.

## Why these modes exhaust the regular solutions

Use the three-dimensional Einstein frame
\[
 ds_5^2=-e^{2a}dt^2+e^{2b_y}dy^2+e^{-2\sigma}\gamma_{ij}dx^idx^j.
\]
The separate reflections remove the two shift vectors, mixed \(ty\) component and \(A_t,A_y\). Reduction of the Einstein term, up to a divergence, gives \(R_\gamma-(\partial a)^2-(\partial b_y)^2-(\partial\sigma)^2\). The Maxwell term becomes \(-k e^{2\sigma}F_\gamma^2\). Use \(F=e^{-2\sigma}*_\gamma d\psi\) with orientation \(x,c,\phi\), dualizing with the Bianchi constraint before eliminating \(F\). This gives \(+2k e^{-2\sigma}(\partial\psi)^2\). The resulting equations are the harmonic map equation and \(R_{ij}(\gamma)=G(\partial_i\Phi,\partial_j\Phi)\), with
\[
 G=\tfrac12\,dd^2+\tfrac32(d\sigma^2-H e^{-2\sigma}d\psi^2).
\]
Here \(dd^2\) denotes the squared differential of the coordinate \(d\). There is no higher-multipole cohomology obstruction. Static odd base vector perturbations with no odd source carry no additional local degree of freedom in 3D gravity. In an angular gauge with vanishing odd tensor the radial momentum constraint is proportional to \((L-2)\) times the remaining odd shift. The familiar magnetic-charge perturbation is already included by dualization.

On the background \(\gamma=dx^2+Dd\Omega^2,\ d=\lambda=\tfrac12\log[(x+1)/(x-1)],\ e^\sigma=E=\sqrt D/r,\ \psi=1/r\). Since \(\lambda'=-1/D\), it is harmonic. Write \(T=-(Xx+1)/r\). In the order \(d,\sigma,\psi\) a parallel frame along this geodesic is
\[
 e_g=(1,T,E^2),\quad e_f=(-3,T,E^2),\quad e_n=(0,H E,T E).
\]
Its Gram matrix is \(\operatorname{diag}(2,6,-3H/2)\). The curved factor has sectional curvature \(-2/3\), and the projected tangent has squared norm \(3/2\). Thus \(R(\cdot,e_g)e_g\) has eigenvalues \(0,0,-1\). [frame.py](frame.py) checks the connection, all curvature entries, frame transport, Gram matrix and Ricci constraints [symbolically](logs/frame.log).

Use the even Regge–Wheeler gauge on the base, killing the mixed radial-angular entry and the traceless angular harmonic. Its two gauge choices are available for \(L>2\). For smooth circle-invariant perturbations the angular gauge function is smooth in \(x-1\) and the radial displacement is \(O(D)\) at the bolt, because the background inverse radial metric is \(D/r^2\). Thus this choice preserves the bolt. The vanishing trace-free harmonic fixes the even angular displacement uniquely for \(\ell\ge2\), and the mixed component then fixes the radial displacement. A single-valued Maxwell gauge gradient has zero projection on the coexact angular potential. Consequently the coefficients in this fully fixed gauge are invariant under smooth gauge changes preserving the specified asymptotic sources and circle. This argument excludes neither coordinate tails in other gauges nor changes of subtraction convention. The angular trace-free Einstein equation sets the fractional radial lapse perturbation to zero, leaving only the fractional angular perturbation \(2KY\). Put \(\delta\Phi=Y(u e_g+v e_f+n e_n)\). The three harmonic map equations and the mixed and angular Einstein equations give
\[
 (Dv')'=Lv,\quad (Dn')'=(L+1/D)n,\quad
 (Du')'=Lu+2K',\quad K'=2u/D,\quad
 (L-2)K=DK''+4xK'.
\]
For example, the variation of the radial map divergence contributes \(2K'\lambda'\) in the tangent direction before multiplication by \(D\). The mixed Ricci tensor gives \(-K'\partial_A Y\), and the radial constraint is the derivative of \(DK'=2u\). The last equation fixes the integration constant in \(K\). Thus the orders are \(0,1,2\), respectively. Inserting \(v=p,\ n=\sqrt D p',\ u=Dp''\) one at a time gives the table. The duality relations give \(A'=-r^2\delta\psi/D\) and \(-LA=r^2\delta\psi'+2(\sigma_1-K)\) for radial amplitudes.

### Induction, regularity and uniqueness

With \(\xi=x-1\) put \(p=\sum a_j\xi^j\). The equation gives
\[
 a_0=1,\quad 2(j+1)^2a_{j+1}=(\ell-j)(\ell+j+1)a_j.
\]
Induction proves positivity through \(j=\ell\), then zero at \(\ell+1\) and at every successive index. These are [Lean theorems](Certificate.lean) `coeff_eq`, `coeff_pos`, `coeff_stop` and `coeff_tail`. Differentiating the equation \(m\) times gives by induction
\(D p^{(m+2)}+2(m+1)x p^{(m+1)}+[m(m+1)-L]p^{(m)}=0\).
Multiplication of \(p^{(m)}\) by \(D^{m/2}\) gives the associated equation. This proves termination and reconstruction for all degrees without extrapolation.

Both poles are smooth because \(JY_c\,d\phi\) is regular and the angular metric is conformal to the sphere. At the cap \(g_{yy}\) and the radial polar metric must have equal fractional change, hence \(3\sigma_1-d_1=0\). All three rows satisfy it, even at odd degrees, with no change of the period. For the other independent solutions replace \(p\) by \(Q_\ell\), whose leading singularity is \(-\log(x-1)/2\). The tangent then gives a pole in \(d_1\) that the other rows cannot cancel. Removing it leaves a logarithm in \(d_1\) from the flat normal. Finally the curved normal has \(D Q_\ell'\to-1\), giving a nonzero conical mismatch since \(H>0\). This excludes every irregular linear combination.

### Asymptotic source and response

Divide the common leading polynomial coefficient out, take the sources in \((d_1,\sigma_1,(\ell+1)A/r)\), and divide the second and third columns by \(\ell,\ell(\ell-1)\) respectively. The leading matrix is
\[
 \begin{pmatrix}-3&0&1\\-X&H&-X\\-1&X&-1\end{pmatrix},\qquad \det=-4.
\]
Thus every source is realized exactly once. For example, the four-dimensional Einstein-frame time metric is \(\sqrt{g_{yy}}\,g_{tt}\), with fractional amplitude \((3\sigma_1+d_1)/2\). Setting the circle source \(\sigma_1-d_1\) and the applied flux source to zero leaves a freely specifiable gravitational source. The smooth cap is a five-dimensional statement. The reduced logarithmic circle scalar diverges there. The reconstructed \(d_1,\sigma_1\) have at worst a simple \(1/r\) remainder and \(A\) is polynomial. The time and circle metric entries have at worst \(r^{-2}\) remainders. There is no free \(r^{-\ell-1}\) mass or dilaton tail or \(r^{-\ell}\) flux-potential tail. Components with extra rational background factors can have longer Laurent series.

For a branch-based check, continue the radial degree to \(\nu\). The leading amplitudes of \(P_\nu(x)\) for powers \(x^\nu,x^{-\nu-1}\) are
\[
 2^\nu\Gamma(\nu+1/2)/[\sqrt\pi\,\Gamma(\nu+1)],\qquad
 2^{-\nu-1}\Gamma(-\nu-1/2)/[\sqrt\pi\,\Gamma(-\nu)] .
\]
These follow by the two-term connection formula for the hypergeometric function with parameters \((-\nu,\nu+1;1;(1-x)/2)\). The second amplitude vanishes at nonnegative integers. Differentiation and the displayed rational reconstruction are regular at \(\nu=\ell\ge2\), and the growing matrix remains invertible. There is no logarithm or independent response. This also distinguishes a generated subleading power from a response under field redefinitions.

The additional doubly odd component \(h_{ty}=f_B(x+1)p'Y\) passes the separate [tensor check](logs/odd.log). It solves \(((x-1)^2\varphi')'=L(x-1)\varphi/(x+1)\) for \(\varphi=(x+1)p'\). The irregular solution fails the vanishing required of a smooth circle one-form. It has the same zero-response conclusion.

