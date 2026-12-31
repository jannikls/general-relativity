# Conditional extension with both fields active

This is a sufficient condition for the **corrected** theorem. It isolates an estimate on the massive field, without postulating an optical coordinate bound, radiation field, mass loss law, or a stress estimate. It is not a global existence theorem for arbitrary compact scalaron data.

Take both normal momenta \(P,B\) in (1) supported in the fixed annulus \([1,3]\), both displacements zero. Use (2) with the same edge normalization. Assume smooth regular solutions on the outgoing domain for the data segment being compared, with the flat central vacuum triangle near the initial corner and vacuum ahead of the pulse. One can first use finite domains as in GLOBAL for the transport bounds. For \(a,w\) of GLOBAL set \(\delta=1/8\). The extra hypotheses are, for \(0\le j\le13\),
\[
 |\partial_{s,r}^j\phi|\le K D\,a^{1/2} w^{-2},\qquad
 |\partial_{s,r}^j\Delta\phi|\le K D_{12}\,a^{1/2+\delta}w^{-2}.
 \tag{20}
\]
Take little-oh of \(r^{-2}\) on compact \(s\)-intervals for the field and its first two derivatives if also identifying the Jordan mass at infinity. Constants in this section can depend on \(K\). The decay in (20) is \(w^{-3/2}\) in the deep interior with extra smallness near the light cone. The difference allowance can absorb a logarithmic phase. These are assumptions on the massive solution in the initial optical normalization. An estimate just in proper time along one trajectory would not suffice.

## Transport with potential

With \(C,U\) from GEOMETRY, write \(J=CC'|d\phi|^2_h+4C^3 C' V\). The base calculation giving (3)–(5) now yields
\[
 \begin{split}
 (\log g)_r&=X^2/(2r)+r C^2\phi_r^2/2,\qquad
 (rb)_r=g(1-r^2 U),\\
 LH&=b_rX/2-grJ/2,\qquad
 |d\phi|^2_h=(b\phi_r^2-2\phi_r\phi_s)/g,\\
 \mu_r&=\tfrac14 f(X^2+r^2 C^2\phi_r^2)+r^2U/2,\\
 \mu_s&=-\tfrac{r^2}{2g}\big[\psi_s(\psi_s-b\psi_r)+C^2\phi_s(\phi_s-b\phi_r)\big],\\
 L\mu&=-\tfrac{r^2}{2g}\big[(L\psi)^2+C^2(L\phi)^2\big]-br^2U/4 .
 \end{split}                                                     \tag{21}
\]
In fact the angular Ricci row picks up \(r^2 U\), the \(rr\) row picks up \(C^2\phi_r^2\), and the \(ss\) minus \(b\) times the \(sr\) row cancels the potential. Differentiate \(r(1-b/g)/2\) and use those rows. The scalar wave calculation has right side \(gr^2J\) before dividing by \(-2r\). On the initial edge the prescription is unchanged with the new \(\mu_i\), and \(C'=0\) at that edge.

These equations imply the bounds below for sufficiently small \(D\). We detail the weights because an absolute integral of the top speed variation using \(a^{-1}\) would lose a logarithm. Through order 12 for single solutions and 11 for differences,
\[
 \begin{array}{c|cc}
     &\text{single}&\text{difference}\\ \hline
 H & D/w^2 & D_{12}w^{-2+\delta}\\
 \psi,\ X & D/(aw)& D_{12}a^{-1+\delta}/w\\
 g-1,\ b-1 & D^2/a & dD_{12}a^{-1+\delta}\\
 g-G,\ b-G & D^2/w & dD_{12}a^\delta/w\\
 b_r & D^2/w^2 & dD_{12}a^\delta/w^2
 \end{array}                                                     \tag{22}
\]
The table is up to fixed multipliers, with derivatives at fixed \((s,r)\). In the \(b_r\) row count the stated number of derivatives on \(b_r\) itself for radial estimates. For mixed derivatives only total order 12 on \(b\) is needed.

First bootstrap all radial \(H\) bounds with a large fixed multiplier. Averages give the second row using \(\int_0^1(a+\theta r)^{-2+\delta}d\theta\le (1-\delta)^{-1}a^{-1+\delta}/w\) (integrate and use \((1-z)^{1-\delta}\ge1-z\)). Write the first equation of (21) as \(g_r=g\,I\). By (9), \(I\) with radial derivatives is bounded by
\[
 C_K D^2\big(a^{-2}w^{-2}+a w^{-3}\big) .
\]
Here and in this argument constants may also depend on the fixed bootstrap multiplier. For \(r\ge a\) improve the first summand to \(a^{-2} w^{-3}\) by differentiating \(1/r\) directly. These integrals give \(g-1=O(D^2/a)\), \(g-G=O(D^2 a/w^2)\), the latter using the improved tail. Differentiate the exponential for radial jets. Also \(|\partial^j U|\lesssim D^2 a/w^4\) by the double zero of \(V\) and (20). Average \(g-gr^2U\) for \(b\), using \(\int_0^\infty a(a+z)^{-2}dz=1\) for its deviation from \(G\). For \(r\ge a\) use \(b_r=(g-b-gr^2U)/r\) and its derivatives, giving \(O(D^2/w^2)\). For \(r\le a,\ s\ge0\), use
\[
 b_r=\int_0^1\theta g_r(s,\theta r)d\theta
        -r g U + r\int_0^1\theta^2 g U(s,\theta r)d\theta
\]
where the last product \(g U\) is evaluated at the scaled radius. This expression follows by subtracting \(r^{-1}\int_0^r z^2 gU\,dz\) from the average of \(g\) and differentiating. It gives the same order even for higher derivatives since \(r\le a\). On the bounded negative-time part use the zero triangle and the moving edge as before. Differences in these coefficient estimates cost an extra \(a^\delta\) and the replacement of \(D^2\) by \(dD_{12}\), directly from the product difference rule.

Now \(\partial_r^j(grJ)=O(D^3/w^4)\) by the zero of \(C'\) and (20). The other source and all commutators cost at most \(C_K D^3/(a w^3)\), using (22). The incoming speed stays between \(-3/4\) and \(-1/4\), so earlier weights are at least \(w/4\) and integration length is at most \(3a\). Integrating \(1/a(z)\) gives a bound \(O(D^3(1+\log a)/w^3)\), still \(O(D^3/w^2)\). The edge jets cost \(O(D)\) by the same transverse recursion as in GLOBAL, with (20) for the additional source jets. In that recursion spatial derivatives of the metric use only lower spatial field jets and time derivatives there can be taken along the known edge. Fix the multiplier above twice the entry contribution, then shrink the data to improve the bootstrap.

For the difference bootstrap, derivatives of the source and the commutators cost at most \(C_K d^2 D_{12} a^{-1+\delta}/w^3\) and \(C_K d^2 D_{12} a^\delta w^{-4+\delta}\), respectively, with either bound allowed in their sum. The latter accounts for a differentiated speed times a differentiated \(H\) difference. The extra undifferentiated speed difference multiplies one additional derivative of the second \(H\) and costs \(C_K d^2 D_{12}a^{-1+\delta}/w^2\). Use
\(\int_{-3}^s a(z)^{-1+\delta}\,dz\le(3+1/\delta)a^\delta\).
The resulting gain is \(O(d^2 D_{12} w^{-2+\delta})\) including the second term, since \(a\le w\) and \(\delta<1\). This improves the bootstrap. Mixed derivatives follow by successively using the \(H_s\) row and differentiating the radial integrals as in GLOBAL. In the expression \(g_r=g I\) use (9) for every derivative involving \(\partial_r\) of \(X^2/r\), and put \(1/r\) on the lower-order factor for pure \(s\) derivatives. The extra terms require only (20). This proves (22).

## Consequences

The integrals defining \(A\) converge, with the bounds \(D/a,\ D_{12}a^{-1+\delta}\) and tail errors \(D/w,\ D_{12}w^{-1+\delta}\), including ten label derivatives. Indeed \(\rho=r C/\sqrt F\) still gives exactly \(\rho u=\sqrt6 r\sinh(\psi/\sqrt6)\). At fixed \(s\), (21) gives the canonical flux of (6), since the massive terms tend to zero in \(\mu_s\). Integrability of \(\mu_r\) and uniform convergence of the time row on compact \(s\)-intervals justify taking this derivative at infinity by integrating first in \(s\). The little-oh condition after (20) makes the change in \(\rho\) due to \(F\) negligible in the Jordan endpoint calculation. A positive limiting canonical mass as \(s\to\infty\) is allowed, as expected for timelike matter.

Use (13) with the new \(G\). Now \(p-s=O(D^2(1+\log a))\) for \(s\ge-3\) and its difference at most \(O(dD_{12}a^\delta)\). On the bounded interpolation annulus in (13) a **value** difference of this size between \(p+r\) and polar time would spoil spacelikeness after differentiating the interpolation. Use instead \(p(\tau)\) near the center with the same interpolation to \(p(s)+R_M(r)\). Then \(p(\tau)-p(s)=\int_s^\tau G\) is over bounded length, with \(\tau-s=r+O(D^2)\), so derivative and difference estimates there remain uniform. On the central vacuum triangle \(g=1\) locally but \(G\) can differ from one. To make the initial lapse exactly one there, replace the inner time by
\[
 p(\tau)-p(0)+(1-G(0))\tau\,\eta(\tau).
\]
Its derivative at \(\tau=0\) is one, so the remaining edge adjustment vanishes near the center. For the radial coordinate use \(\rho\) except during initialization, when one can add \(t\eta(t)\sqrt{2/3}\,r B(r)/2\) to \(\rho\) to cancel its initial normal velocity. This preserves the initial areal gauge and gives fixed lapse and shift. The radiating chart uses the actual Jordan areal radius for all \(t\ge1/8\).

In the exterior the change \(\rho-r\) with derivatives now costs \(O(D\sqrt a/w)\) by (20). The inverse displacement in (15) is bounded by \(C D_{12}(1+t)^\delta\) from the bounds on \(p\), the logarithmic tortoise displacement and (22). For the affine profile inverse at fixed \(Q\), the displacement on the radiating part costs \(O(dD_{12}a^\delta)\). As in (15) these estimates follow by the bounded inverse matrix and a local comparison in data. Thus the profile is Lipschitz in the affine label as well, through nine derivatives with weight \(a^{1-\delta}\).

In the exterior, (16) now has \(O(D\sqrt a/r)\) in the metric and connection errors, and \(O(D/r^2)\) in the single field error. The same \(O((1+D\sqrt a)/r)\) controls \(\partial^2 Q\). In (17) the larger metric and optical errors multiply two profile factors, giving at most \(C D^2/(a r^3)\). The difference of the field error costs \(C D_{12}w^\delta/r^2\) and all differences in (17) cost at most \(C dD_{12}w^\delta\) in place of \(D^2\), using one spare derivative for the chart. The interior still has \(u=O(D/w^2)\) and uniformly bounded metric derivatives. The same center estimates apply in a smooth polar chart by the assumed regularity and (20)–(22), with \(\rho/r=C/\sqrt F\). Thus the sum in (12) is bounded at each time by
\(C dD_{12}(1+t)^{-2+\delta}\).
This proves conditional integrability with both fields active. The missing step is precisely to construct a global regular solution with the massive estimates (20), or replace those estimates by weaker bounds that still close this argument.
