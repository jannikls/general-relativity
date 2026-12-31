# Real Euclidean boundary problems in four dimensions

Use positive definite metrics, outward normals, a positive scalar curvature for a round sphere, and units with \(\hbar=c=k_B=1\). Let \(\omega_j\) be the unit sphere volume form. Radii, the mass parameter \(m=GM\), magnetic parameter \(q\) and Euclidean periods have units of length. Use \(|H|^2=H_{abc}H^{abc}/3!\) and the action
\[
 I_0={1\over 16\pi G}\int\sqrt g\,(-R+F_{ab}F^{ab}+|H|^2)
 -{1\over8\pi G}\int_{\partial}\sqrt h\,(K-K_0).
\]
Subtract the flat embedding with the **induced** period at each outer cutoff. At junctions use the two separate GHY terms with no subtraction. Use closed real fluxes held fixed, with natural variational boundary conditions on the exact part, no electric Legendre term. Additional free fields contribute a renormalized \(W\) depending on state and gluing. [EFT terms](EFT.md) are kept separate.

Varying the inverse metric yields
\[
 R_{ab}=2F_{ac}F_b{}^c-\tfrac12g_{ab}F^2-v_av_b,\qquad v=*H.
\]
Indeed \(H_{acd}H_b{}^{cd}/2=g_{ab}v^2-v_av_b\). The matter equations are closure and co-closure. A real scalar with ordinary positive kinetic term gives a **positive** outer product instead. The fixed-flux formulation is important to the sign. Positive definite geometry has no nonzero null vector. There is no direct Euclidean NEC.

## A finite-cut proof of the obstruction

Take any two disjoint outer cross sections in different ends of a connected complete manifold with no interior boundary or singularity. For a standard C¹ asymptotically Euclidean end, \(H_{\rm out}=3/r+o(1/r)\), and for a thermal product end asymptotic to \(S^1_\beta\times\mathbb R^3\), \(H_{\rm out}=2/r+o(1/r)\). Here H with a subscript denotes the trace of the second fundamental form. The outward directions point into the tails. Choose large finite cuts with positive traces. A shortest segment exists between the compact cuts. It leaves the first towards the interior and reaches the second from the interior, since a detour through either tail could be shortened. It meets both orthogonally.

Parallel transport an orthonormal triple perpendicular to the segment. Both endpoint triples are tangent to the cuts. Vary with endpoints free on those cuts. Each second variation of the energy is nonnegative. The parallel derivative term vanishes. The endpoint term is the difference of the tangential accelerations projected on the segment direction, hence **minus** both outward second fundamental forms. Summing gives
\[
 0\le \sum_{i=1}^3 I_i=-H_{1}-H_{2}-\int_0^L {\rm Ric}(T,T)\,ds.
\]
In particular the integrated Ricci curvature on this segment must be strictly negative. This rules out even two such ends in vacuum and survives any number of other ends. This proof uses neither rotational symmetry nor positive mass. It applies also to Ricci-nonnegative matter. Alternatively, limiting shortest segments through a compact separator give a line. By [Cheeger–Gromoll splitting](https://sites.math.northwestern.edu/~byzhou01/cheeger_gromoll_splitting.pdf) a complete Ricci-nonnegative space with this line is a product with the line. The other factor must be compact, since if it were noncompact the product would have a single end (connect the two far half-spaces outside a large compact box through a point outside the transverse compact set). Linear ball growth contradicts either asymptotic volume lower bound.

These arguments allow a one-ended geometry with nontrivial internal topology. A quotient cone, a brane, a complex saddle or a real-time branched history requires a different argument. A multi-copy boundary condition need not produce multiple complete ends.

## Direct scalar and Maxwell tests

For \(dx^2+A^2d\tau^2+r^2d\Omega_2^2\) the sectional curvatures in radial-circle, radial-angular, circle-angular and two-angular planes are
\[
 -A''/A,\quad -r''/r,\quad -A'r'/(Ar),\quad (1-r'^2)/r^2
\]
with multiplicities 1, 2, 2, 1. Spherical invariant Maxwell fields have equal orthonormal radial and circle Ricci components, including a real radial electric field. Thus \((r'/A)'=0\), impossible across a smooth two-ended neck with \(A>0\). A smooth zero of A caps the circle as a disk and cannot provide an interior traversing cylinder. In the round three-sphere problem \(R_{xx}=-3a''/a\), making the sign at a strict quadratic minimum explicit. The global argument covers degenerate minima too.

A spatially infinite massless gas in Gibbs equilibrium with finite period at infinity has nonzero limiting energy density. For ideal massless SM plus gravitons the flat leading term is \(\pi^2(30+7\cdot90/8)/(30\beta^4)\). Flat geometry at infinity with decaying curvature cannot solve the backreacted equation with that source and vacuum subtraction alone. A finite bath, compensating source, or non-equilibrium state changes the problem. An outgoing luminosity is also incompatible with a real time-reflection-invariant static source with vanishing mixed component. This does not exclude evaporating, state-dependent saddles. A subtraction of hot flat space in a free energy comparison alone does not remove a local stress tensor.

## Smooth three-form solutions

**Round ends.** Set \(ds^2=dx^2+a^2d\Omega_3^2\), \(H=h\omega_3\). The radial and angular equations give
\[
  a'^2=1-b^4/a^4,\qquad a''=2b^4/a^5,\qquad h^2=6b^4.
\]
In \(dx=a\,d\eta\), \(a^2=b^2\cosh(2\eta)\), with both ends complete. The closed form is co-closed since its dual is radial. Here \(R=-6b^4/a^6\), the subtracted boundary integrals vanish as \(a^{-2}\), and
\[
 I_{\rm GS}=\frac{2\pi^2}{16\pi G}\,12b^4\int_{-\infty}^{\infty}\frac{d\eta}{a^2}
 =\frac{3\pi^2 b^2}{4G}.
\]
Each side contributes half with the minimal equator as an unsubtracted boundary. There is no independent thermal circle. Use \(\bar M=(8\pi G)^{-1/2}\), \(H_c=\bar M H\), so the canonical term is \(\int |H_c|^2/2\). For \(\Phi=\int_{S^3}H_c\),
\[
 I_{\rm GS}=\sqrt{3/2}\,\pi\bar M|\Phi|.
\]
If \(\Phi=N/f_a\), this reads \(\sqrt{3/2}\pi |N|\bar M/f_a\) in that convention.

**Thermal ends.** Instead take \(\tau\sim\tau+\beta\), \(H=h\,d\tau\wedge\omega_2\). Its dual is radial, so \(R_{\tau\tau}=0\) implies \(r^2 A'=\mathrm{const}\). Equal asymptotic lapses force \(A=1\). Then \((rr')'=1\) by the angular equation. Centering the minimum gives
\[
 ds^2=d\tau^2+dx^2+(x^2+b^2)d\Omega_2^2,\qquad
 h^2=2b^2,\qquad R_{xx}=-2b^2/(x^2+b^2)^2.
\]
The GHY remainder is \(O(1/r)\) at each end. Integration of \(4b^2/r^4\) with measure \(4\pi\beta r^2dx\) yields \(I_H=\pi\beta b/G\). This solves the real equations with zero asymptotic mass and no Schwarzschild bolt. It cannot describe the same fixed flux as two disconnected regular cigars. On either cigar the outer \(S^1\times S^2\) bounds a compact interior, so Stokes gives \(\int H=0\). Here the two integrals are \(\pm4\pi\beta h\). This is an exact ensemble obstruction even when the action is small.

## Smooth constrained vacuum comparison

One can also hold fixed a nonlocal geometric functional. This illustrates the dependence on the constraint. Choose the cohomology class of \(H_0=\omega_3\) or \(d\tau\wedge\omega_2\) and let \(C[g]\) be the minimum of \(\int |H_0+dB|^2\) in the completion of compactly supported exact changes in the form norm. The representative displayed above is orthogonal to that subspace by co-closure. Under compactly supported smooth metric changes the norms are uniformly equivalent. Projection onto the same closed subspace depends differentiably on the metric near the background by bounded inversion of the restricted Gram operator. The first derivative of the minimum thus varies only the metric at the minimizer.

Extremize \(I_{\rm grav}+\lambda(C-C_*)\). The displayed smooth metrics solve the constrained equations with \(\lambda=h^2/(16\pi G)\). On these branches the constraint determines b uniquely. In order, the two values are \(C=\pi^3/b^2\) and \(C=4\pi^2\beta/b\). The constrained actions are **half** the corresponding flux actions. They have form \(D/C\) with D positive and independent of C at fixed outer data, and derivative \(-D/C^2=-\lambda\). Releasing the constraint gives no interior stationary point. The dependence on an auxiliary class is explicit. This geometric constraint in vacuum supplies no evidence about the measure of this sector in the original gravitational integral.

For the literal local throat constraint, its wall source and the multi-ended examples see [JUNCTIONS.md](JUNCTIONS.md).
