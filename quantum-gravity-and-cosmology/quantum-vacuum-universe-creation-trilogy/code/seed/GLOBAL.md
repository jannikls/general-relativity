# Complete small solutions with a radiation field

This proof applies to a subclass of the data in the stated problem. Use (1)–(5) of [GEOMETRY](GEOMETRY.md) with \(B=0\) and smooth \(P\) supported in \(1\le r\le3\). Take the stated problem's \(D\) sufficiently small. In particular \(\|P\|_{C^{13}}\lesssim D\). For a radial derivative on the annulus use \(\partial_r^k P=(n\cdot\partial_x)^kP\) with direction held fixed, integrate in angles and apply \(|v|^2\le2\int |v v'|\) on the radial line. The proof also gives the entire wedge \(s\le-2\) if a small \(B\) is inserted in \(1<r<3/2\). No estimate on the massive interior is used in that assertion.

Write \(a=1+\max(s,0),\ w=a+r\). For \(s\le-3\) the solution is vacuum with \(H=0,\ g=1/f_i(-s),\ b=g(1-2M/r)\). For \(s\ge-3\) we prove
\[
 |H|\le x/w^2,\quad |H_r|\le x/w^3,\quad
 1\le b\le g<2,\qquad x=K D\le 1/256,                       \tag{7}
\]
and, up to total order 12,
\[
 |\partial_{s,r}^\alpha H|\lesssim D/w^2,\quad
 |\partial^\alpha \psi|\lesssim D/(aw),\quad
 |\partial^\alpha(g-1,b-1)|\lesssim D^2/a^3 .              \tag{8}
\]
All bounds in (8) hold on differences with \(D\) replaced by \(D_{12}\) and \(D^2\) by \((D_1+D_2)D_{12}\). The same convention applies to subsequent estimates with these degrees. Constants are uniform over the small ball and time. Smoothness of higher orders on compact sets does not require higher norms small.

## Incoming characteristics and the low orders

Start (3) at \(s=-3\) with zero \(H\) and use the prescribed data on \(r=e\) for \(s<0\). The incoming speed is \(-b/2\) and the edge speed is \(-1\). On that edge,
\[
 H_r=b_r H-2\,dH_e/ds .
\]
This follows by subtracting the transport equation from the edge derivative. Choose the fixed \(K\) so large that \(M\le x^2/100\) and the data for \(w^2H,w^3H_r\) there cost at most \(x/32\) each. This is possible by (1), \(b_r=(g_e-1)/e\) on the edge and the annulus support. These bounds hold as well for the exterior wedge with \(D\) counting both momenta.

Bootstrap the first two bounds of (7). For \(e=0\),
\[
 X=r^{-1}\int_0^r z H_z\,dz,\qquad |X|\le xr/(2a w^2).
\]
The same estimate holds for \(0<e<1\) by starting the integral at \(e\), since \(H_e=0\) there. For \(e\ge1\) use \(|\psi|\le x/(aw)\), by integrating \(x/w^2\), and \(r\ge1=a\). Thus in all cases \(|X|\le4xr/(a w^2)\). The exponent for \(g\) is at most \(8x^2 a^{-2}\int_0^\infty z(a+z)^{-4}dz=4x^2/(3a^4)\). Since \(g_e\le(1-2x^2/100)^{-1}\), this gives \(1\le b\le g<2\), with \(g-1\lesssim x^2/a^4\).
From
\[
 g_r\le16x^2r/(a^2w^4),\quad
 b_r=r^{-2}\left[e(g_e-1)+\int_e^r z g_z\,dz\right],
 \qquad b_{rr}=(g_r-2b_r)/r
\]
obtain
\(0\le b_r\le6x^2r/(a^3w^3),\ |b_{rr}|\le28x^2/(a^3w^3)\).
Indeed the integral of \(z^2/(a+z)^4\) from zero to \(r\) is \(r^3/(3a w^3)\), and a nonzero edge term has \(r\ge1,\ a=1\) and \(e(g_e-1)\le 2M/(1-2M)\). Differentiating (3) now gives
\[
 |LH|\le12x^3/(a^4w^3),\qquad
 LH_r=b_r H_r+(b_{rr}-b_r/r)X/2,\qquad
 |LH_r|\le74x^3/(a^4w^4).
\]
On an incoming segment ending at \((s,r)\), an earlier point at \(z\) has radius at least \(r+(s-z)/2\), so its weight is at least \(w/2\). Also \(\int_{-3}^\infty a^{-4}ds=10/3\). The improved multiples of \(x\) in (7) are at most
\[
 4/32+12\cdot8\cdot(10/3)x^2,\qquad
 8/32+74\cdot16\cdot(10/3)x^2 ,
\]
both below \(1/2\). These are among the [paired arithmetic checks](CERT.md). The improvement controls the incoming part even after the initial pulse has passed. In particular \(|\psi|\le x/(aw)\) keeps \(W=\operatorname{sech}^2(\psi/\sqrt6)>1/2\).

## Construction, derivatives and stability

Here are details of the regularity argument, including the apparent divisions by \(r\). Near the corner \((0,0)\) the solution is zero in its scalar entry. In fact for \(-1<s\le0,\ e\le r<(1-s)/2\) it is vacuum with \(g=b=1\). The data there are zero, the outer boundary is the incoming line of speed \(-1/2\) in the zero solution, and the integrals in (3) use only smaller radii. This triangle, continued a short way past zero, is preserved by iteration starting with zero there. Outside the triangle and for negative \(s\) one only divides by radii bounded away from zero or integrates a zero integrand near zero. For \(s\ge0\), use
\[
 \psi=\int_0^1 H(s,\theta r)d\theta,\quad
 X/r=\int_0^1\theta H_r(s,\theta r)d\theta,\quad
 (X^2/r)'=2X_r(X/r)-(X/r)^2
 \tag{9}
\]
where the prime is radial. Thus \(\partial_r^k(X^2/r)\) for \(k\ge1\) requires at most \(k\) derivatives of \(H\), including at zero. The same averaging formula applies to \(b\) from \(g\). At \(s=0\) the moving endpoint terms match to all orders by the vacuum triangle.

There is a direct iteration that needs no assumption of local well-posedness at the center. Work first on \(-3\le s\le S,\ e\le r\le R-(s+3)\) with outer edge moving inward at speed one and \(R>S+6\). Start with \(H_0=0\). Compute \(\psi_n,X_n,g_n,b_n\) by (3) from \(H_n\) using the prescribed metric edge values. Solve
\[
 (\partial_s-b_n\partial_r/2)H_{n+1}=b_{n,r}X_n/2
\]
with zero entry at \(s=-3\) and the given \(H_e\) at \(r=e>0\). Integrate along the ODE \(dr/ds=-b_n/2\). For a smooth Lipschitz speed this ODE follows by iterating the integral on steps shorter than half the reciprocal Lipschitz bound, and differentiating the integral gives the derivative equations. Under (7) for the input, the speed stays strictly between \(-1\) and zero. Backwards the curves stay inside the outer edge and hit the initial line or moving edge, where transversality is \(1/2\). There is no entry from the center. The two formulas match smoothly on the characteristic from the initial corner since the prescribed pulse is flat there and the sources are smooth. Indeed at the corner all field jets vanish inductively by the equation and the vanishing edge jets. Differentiated transport gives equality of the two traces along that characteristic by uniqueness of the successive linear ODEs. On the vacuum triangle the previous iterate gives zero source and speed \(-1/2\), proving the claim above by induction.

For every iterate the first two bounds of (7) hold. The entry derivative now equals \(b_{n,r} X_{n,e}-2\,dH_e/ds\), with \(X_{n,e}=H_e\) or zero for the first step. Take \(K\) large enough for both. In the differentiated equation the term \(b_r H_r\) of the exact calculation becomes \(b_{n,r}(H_{n+1,r}+H_{n,r})/2\). Bootstrap the new derivative through its first possible exit. The same 74 majorant and strict improvement apply. Thus the low bounds hold uniformly in the iteration and on every finite domain.

In the uniform norm the coefficient and source differences are bounded by a domain constant times the difference of the inputs. Near zero use \((X_n+X_{n-1})/r\) bounded by (9) in the difference of squares and \(b_r=\int_0^1\theta g_r(s,\theta r)d\theta\). The speed difference multiplies a uniformly bounded first derivative. Consequently, with \(E_n(s)=\sup_r|H_{n+1}-H_n|\),
\(E_n(s)\le C\int_{-3}^s E_{n-1}(z)dz\) for \(n\ge1\). Repeated integration gives the bound \(\sup E_0\, C^n(S+3)^n/n!\). The iterates converge uniformly, and the same inequality for two solutions gives uniqueness.

The following higher-order bounds apply to all iterates. Uniform bounds one order higher imply convergence of each radial derivative by difference quotients, since the approximation error is bounded by the step times the next derivative bound. One-sided quotients suffice at the endpoints. The equation then gives convergence of first time derivatives, and repeated differentiation gives smoothness. Thus the limiting solution really solves (3). Uniqueness makes the finite domains agree as \(R,S\) grow.

Here are the continuation bounds in detail. Let \(Y_k\) be the slice supremum of \(w^2|\partial_r^k H|\), using a finite incoming domain if necessary. Induct on \(k\ge2\) through 13 with all lower orders \(O(D)\). The edge derivatives have weight bounded there and size \(O_k(D)\) uniformly in the iterate number. To see this, differentiate the iterate equation \(k-1\) times radially and subtract from the derivative of the \((k-1)\)-st jet along the edge. The coefficient on the new \(k\)-th jet is \(-1/2\). All other terms are lower jets at this or the preceding iterate, their already prescribed tangential derivatives, and known smooth edge functions by (3). Recursing gives, also after \(j\) tangential derivatives, bounds using derivatives of \(P\) through \(k+j\) and smooth functions of the metric data. The initial zero iterate has zero jets. At order \(k\), writing \(Z=D+Y_k\), the radial bounds are
\[
 |\partial_r^k X|+|\partial_r^k\psi|\lesssim_k Z/(aw),\quad
 |\partial_r^k (X^2/r)|\lesssim_k DZ/(a^2w^2),\quad
 |\partial_r^{k+1}g|\lesssim_k DZ/(a^2w^2),\quad
 |\partial_r^{k+1}b|\lesssim_k DZ/(a^3w).
 \tag{10}
\]
To see the first bound average the differentiated integrand and use \(\int_0^1(a+\theta r)^{-2}d\theta=1/(aw)\). For the second use (9), with the same bound on derivatives of \(X/r\) through \(k-1\). For \(k=0\) instead use \(|X|\le4xr/(aw^2)\). Differentiate \(g_r=gX^2/(2r)\) and average \(g\) for the last two estimates. For \(s<0\), on \(r\ge1/2\) one can differentiate \(r\psi\) and \(rb\) directly, using \(b_r=O(D^2/w^2)\) at large radius. All lower orders obey the corresponding estimates with \(Z\) replaced by \(O(D)\). Terms of top order occur only linearly.

In \(L\partial_r^k H\) the terms are derivatives of \(b_r X/2\) or constant multiples of \(\partial_r^i b\,\partial_r^{k+1-i} H\), \(1\le i\le k\). Thus their total is bounded by \(C_k D^2 Z/(a^3 w^2)\). Integration gives
\[
 Y_k(s)\le C_k D+C_k D^2\int_{-3}^s (D+Y_k(z))a(z)^{-3}\,dz .
\]
For uniform estimates first take \(Y_k\) to be the maximum up to any finite iteration index. The same inequality holds since every commuted product is evaluated on one of those iterates, with the highest derivatives on the current solution or the input. The zero iterate satisfies the bounds trivially. Bounding by the right side and multiplying its differential inequality by the corresponding negative exponential proves \(Y_k\lesssim_k D\) uniformly. At arbitrary higher finite orders on bounded domains replace lower bounds and initial norms by their finite constants. The resulting linear inequality still precludes blowup.

For the difference write the transport operator of the first solution on the left. The extra undifferentiated speed difference multiplies \(\partial_r^{k+1} H_2/2\), available through \(k=12\). With \(d=D_1+D_2\) and \(Z_\Delta=D_{12}+\sum_{j=0}^{12}\sup w^2|\partial_r^j\Delta H|\), the first estimate in (10) costs \(Z_\Delta\) and the coefficient estimates cost \(d Z_\Delta\) in place of \(DZ\), by factoring each product difference. For order zero in \(\Delta g\), integrate the second bound with \(|X_1+X_2|/r\lesssim d/(aw^2)\), obtaining \(|\Delta g|+|\Delta b|\lesssim d Z_\Delta/a^3\) including the edge. Hence \(Z_\Delta(s)\le C D_{12}+C d^2\int_{-3}^s Z_\Delta a^{-3}\), which gives the claim.

Finally take time derivatives by \(H_s=(bH_r+b_rX)/2\) in order of increasing time count. Once \(H\) is bounded at a given time count, (3) gives the coefficients at that count. For pure time derivatives of \(X^2/r\) put \(1/r\) on the factor with fewer derivatives via (9), using one radial derivative there, available within the order budget. For at least one radial derivative use the last identity of (9). Integrate in \(r\) using \(\int_0^\infty w^{-2}dr=1/a\) for \(g\), then average for \(b\). The moving edge terms for negative \(s\) are smooth bounded data supported away from \(e=0\), with a factor \(1/r\) in each differentiated average. This proves (8) and the difference bounds.

## Regular center and profile

Near \(r=0\) use the local time \(\tau\) given by solving \(ds/dr=-1/b\) from \(s(0)=\tau\). Differentiating the integral gives \(s_\tau=\exp(\int_0^r b_s/b^2\,dz)>0\) along the curve. The diagonal metric is \(-\alpha^2d\tau^2+f^{-1}dr^2+r^2d\omega^2\) with \(\alpha=\sqrt{gb}\,s_\tau\). It has \(f=\alpha=1+O(r^2)\) at fixed \(\tau\), using (3). For smoothness check parity. In this paragraph use radial derivatives at fixed \(\tau\). Inserting the diagonal inverse in the base Ricci formulas above (subtract the normalized time and radial rows to cancel base curvature) gives
\[
 f_r=(1-f)/r-rE,\quad
 (\log\alpha)_r=(1-f)/(2rf)+rE/(2f),\qquad
 E=(\psi_\tau^2/\alpha^2+f\psi_r^2)/2.
\]
The wave equation reads
\((r^2\alpha\sqrt f\,\psi_r)_r=r^2\partial_\tau(\psi_\tau/(\alpha\sqrt f))\).
Its order-one coefficient gives \(\psi_r(0)=0\). Inductively if all odd coefficients through \(2l-1\) vanish, the coefficient of degree \(2l-1\) of \(E\) vanishes (the possible as yet unknown odd field term differentiates to degree \(2l\)). The two metric rows then give zero coefficients at \(2l+1\), and the wave row gives \((2l+1)(2l+2)[r^{2l+1}]\psi=0\). This proves evenness of all jets. Taylor expansion with remainder now makes the radial scalars and \((f^{-1}-1)n_i n_j\) smooth Cartesian fields. Quantitatively an even scalar with \(k\) bounded radial derivatives has bounded Cartesian derivatives through \(k\) on the unit ball by subtracting its polynomial through \(k-1\) and using \(\partial_i r=n_i,\ \partial_i n_j=(\delta_{ij}-n_i n_j)/r\). The same proof works for a radial coefficient vanishing quadratically multiplying \(n_i n_j\). Smooth time derivatives and differences obey these assertions. Thus the solution is regular at the center.

Set \(G(s)=g(s,\infty)\), \(A(-s)=\int_e^\infty H(s,z)dz\). Uniform tail bounds give, through order 11,
\[
 |\partial_s^j A|\lesssim D/a,\quad
 |\partial_s^j(r\psi-A)|\lesssim D/w,\quad
 |\partial_s^j(G-1)|\lesssim D^2/a^3,\quad
 |\partial_s^j(g-G,b-G)|\lesssim D^2/(a^2 w).
 \tag{11}
\]
For the last bound, \(\partial_s^j X=O(D/(aw))\) gives a tail \(O(D^2/(a^2r^2))\) for \(g-G\) at \(r\ge a\), by integrating \(X^2/r\). At \(r<a\) use (8). Integrating these two bounds to average \(g-G\) proves the stated estimate for \(b-G\) (the edge term is \(O(D^2/r)\) for \(e\ge1\)). Positive radial derivatives obey the same or stronger bounds by (8)–(10) and the equations. Every estimate holds on differences by the preceding argument. Integration and differentiation commute here by the uniform integrable bounds on compact \(s\)-intervals. Since \(\rho u=\sqrt6 r\sinh(\psi/\sqrt6)\), its limit is the same \(A\). This proves existence and Lipschitz dependence in the initial label. Changing to the affine label below preserves these conclusions through order ten by one extra derivative and the inverse rule.
