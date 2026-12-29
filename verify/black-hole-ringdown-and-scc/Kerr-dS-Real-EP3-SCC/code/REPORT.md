# Conventions for HIGH_M.md

The following conventions are reproduced from the project report for use with the preserved analytic proof. The full exposition appears in Sections 1–3 of the paper. For each fixed rotating uncharged geometry with three distinct positive horizons and a fixed finite nonnegative mass, the quantity in the claim is
\[
 \beta=\inf_{\omega}\frac{-\operatorname{Im}\omega}{\kappa_-}
\]
over nonstationary decaying exterior quasinormal modes of all angular sectors. At the event and cosmological horizons the prescribed radial powers in inward distance have exponents
\(-iK(r_i)/|D'(r_i)|\). The angular branches are regular at both poles. The assertion is a strict upper bound on this infimum. The code checks polynomial identities, while the compactness, analytic continuation and Fredholm arguments are mathematical proofs.

## Conventions and first-principles calculation

Set \(h=\Lambda/3,\ u=\cos\theta,\ X=1+ha^2,\ \rho^2=r^2+a^2u^2\) and
\[
 D=(r^2+a^2)(1-hr^2)-2Mr+Q^2,\quad B=(1-u^2)(1+ha^2u^2).
\]
In [derive.py](derive.py) the starting quadratic form is
\[
 g=\frac{-D(dt-a(1-u^2)d\phi/X)^2+B(a\,dt-(r^2+a^2)d\phi/X)^2}{\rho^2}
 +\rho^2(dr^2/D+du^2/B).
\]
The azimuth has period \(2\pi\). SymPy computes the inverse by cofactors and verifies the identity matrix and \(\sqrt{-g}=\rho^2/X\). Substituting \(e^{-i\omega t+im\phi}R(r)S(u)\) into the divergence operator and multiplying by \(\rho^2\) gives
\[
 (DR')'+(K^2/D-L-\mu^2r^2)R=0,\qquad
 (BS')'+(L-J^2/B-\mu^2 a^2u^2)S=0,
\]
\[
 K=(r^2+a^2)\omega-amX,\quad J=a\omega(1-u^2)-mX .
\]
The field is electrically neutral even when Q is nonzero. Here \(\Omega_i=aX/(r_i^2+a^2)\). The norm of the horizon generator has radial derivative \(-D'_i\rho_i^2/(r_i^2+a^2)^2\) on that horizon. Comparing to proper radial distance gives \(\kappa_i=|D'_i|/[2(r_i^2+a^2)]\). The time convention with both t and φ divided by X in the metric instead multiplies the frequency here and the surface gravities by \(1/X\).

**Geometry chart.** Set \(r_+=1,\ r_-=x,\ r_c=c,\ d=x+1+c,\ f=a^2/(a^2+Q^2),\ b=\mu^2/h,\ s=i\omega/\kappa_c\). The fourth root is \(-d\). Put \(A=(d^2+x^2+1+c^2)/2\). Vieta gives
\[
 a^2=2fxcd/(A+\sqrt{A^2+4fxcd}),\quad h=1/(A+a^2),\quad
 Q^2=(1-f)hxcd,\quad 2M=h(x+1)(x+c)(1+c).
\]
The chart is locally reversible from ordered simple roots and scaling by M. [identities.py](identities.py) checks the polynomial, all three derivatives and both log gauges. The cubic slices have \(c=2\) and respectively \(f=1,1/2\). The proof variables are printed as balls in [certify.log](certify.log) in order \(s,L,x,b,L_1,L_2\). For example, the first point has \(x\approx0.692133992719436, b\approx0.454134488521452\).
