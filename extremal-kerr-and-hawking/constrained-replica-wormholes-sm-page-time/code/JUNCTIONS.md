# Finite actions with thermal ends

These are stationary metrics of specified constrained functionals. There is a jump in extrinsic curvature. The calculation specializes and adapts [Di Ubaldo, Iliesiu and Maskalaniec, §§3–5](https://arxiv.org/pdf/2611.33415) to four dimensions, zero cosmological constant, real magnetic flux and common period. See [the literature discussion](PRIORITY.md). One product cylinder has **two** ends. More ends require a different core.

## Exterior and cigar

Take
\[
 f=1-2m/r+q^2/r^2,\quad ds^2=f\,d\tau^2+dr^2/f+r^2d\Omega_2^2,
 \quad F=q\omega_2,\qquad \tau\sim\tau+\beta .
\]
The orthonormal Ricci eigenvalues are \((-1,-1,1,1)q^2/r^4\), and the scalar curvature vanishes. For a truncation at \(r=b\) the three terms in units of \(\beta/G\) are
\[
 \begin{split}
 \text{outer GHY}&=\lim_{r\to\infty}-\tfrac12(r^2f'/2+2rf-2r\sqrt f)=m/2,\\
 \text{inner GHY}&=\tfrac12(b^2f'(b)/2+2bf(b)),\\
 \text{Maxwell}&=q^2/(2b).
 \end{split}
\]
They sum to \(m+bf(b)\). Fixing the outer proper period at a finite cutoff replaces the coordinate period by its redshifted value, approaching the specified period in the limit. The subtracted answer is finite before this final limit. For a regular neutral cigar there is no inner boundary. The tip is smooth at \(R=r_s=2m\) for \(\beta=4\pi R\). Thus
\[
 I_1=\beta M/2=\beta^2/(16\pi G)=4\pi GM^2=\pi R^2/G=:B.
\]
The conical family at arbitrary bolt radius u has extra action \(-\pi u^2(1-\beta/(4\pi u))/G\) from the distributional scalar curvature. Together with the outer term this gives \((\beta u/2-\pi u^2)/G\), stationary at R with second derivative \(-2\pi/G\). This family alone does not determine the [GPY eigenvalue](SPECTRUM.md).

## Direct double

Glue two identical exteriors at b. Write \(z=\sqrt{f(b)}>0\), and constrain the induced three-volume \(V=4\pi\beta b^2 z\) by \(\lambda(V-V_*)\). The principal curvatures toward each infinity are \(f'/2z,z/b,z/b\). The isotropic wall equation requires \(bf'=2f\), giving
\[
 m={b+2q^2/b\over 3},\qquad z^2={1-q^2/b^2\over3},\qquad
 \lambda=-{z\over 2\pi G b},\qquad b>|q|.
\]
Indeed the jump of \(K^i{}_j-K\delta^i{}_j\) in a common normal is \(-4z/b\) times the identity, equal to \(8\pi G\lambda\delta^i{}_j\). The outer branch has \(mb>q^2\) and f grows to one. The flux is closed across the wall and has zero normal contraction. The Lagrange term vanishes on the constraint. Direct summation gives
\[
 I_2={\beta\over3G}(4b+2q^2/b).
\]

A variational check, also obtained by specializing [2611.33415, (E.41)–(E.42)](https://arxiv.org/pdf/2611.33415), uses \(d=V_*/(4\pi\beta)>0\). Eliminate m by matching at arbitrary b. In units \(\beta/G\) the two exterior actions sum to
\[
 A=b+q^2/b+d^2/b^3,\quad A'=1-q^2/b^2-3d^2/b^4,\quad
 b^2={q^2+\sqrt{q^4+12d^2}\over2}\ \text{at stationarity}.
\]
This is the unique positive critical radius. Its Hessian is \((4-2q^2/b^2)/b>0\). The family gives a one-to-one radius label at fixed q and period. A literal area constraint on just the two-sphere would have no time stress and would fail the time component of the Israel equation for \(z>0\). The three-volume constraint fixes b **on this branch**. It is not equivalent to freezing b under arbitrary variations.

The **released** derivative is \(\beta(4-2q^2/b^2)/(3G)>0\), with \(dI_2/dV_*=-\lambda\). There is no unconstrained interior saddle. In the neutral equal-mass comparison with a regular disconnected black hole, \(m=R/2\) fixes \(b/R=3/2\). Fixing only the outer period would not impose that mass on a truncated exterior. The two actions differ by \(6B\) at equal mass. A shell does not act as a replica fixed surface of codimension two.

## Multiple ends with real magnetic flux

For \(n\ge3\) take \(\Sigma_{0,n}\times S^2_b\), with Gaussian curvature \(-1/b^2\) on the first factor, \(q=b\) everywhere. Product Ricci and Maxwell tensors agree. At each seam take equal \(z>0\) with \(m=b(1-z^2/2)\), induced length \(L=\beta z\) and outward geodesic curvature of the core \(k=-3z/(2b)\). In fact the exterior principal curvatures are \((-z/(2b),z/b,z/b)\), the core ones are \((k,0,0)\). Their difference is isotropic with multiplier \(-z/(4\pi G b)\) per seam. Exterior f is positive since \(0<m<b\) for the small z used here. Magnetic flux is global on the sphere factor.

For an explicit existence range put \(s=3z/2<1\), \(w=b\operatorname{artanh}s\), \(L_0=L\sqrt{1-s^2}\). Start with a hyperbolic pair of pants with geodesic cuffs \(L_0\) (double the right-angled hexagon with alternating sides \(L_0/2\)). Glue \(n-2\) copies in a tree. Remove inward strips of width w from the n external cuffs. In a collar the circumference grows by \(\cosh(w/b)\), and the remaining core has outward curvature \(-\tanh(w/b)/b\). By the [hyperbolic collar theorem](https://pmc.ncbi.nlm.nih.gov/articles/PMC6432971/) the strips are disjoint if
\[
 \sinh(L_0/(2b))\sinh(w/b)<1.
\]
This holds e.g. at \(b=1,\beta=4\pi,z=1/100\). The core area is \(b^2[2\pi(n-2)+nkL]\). For an annulus the required negative k would force a negative area, explaining the separate two-ended construction.

In the core the magnetic bulk term is the area divided by \(2G\), and the inner-side GHY sum is \(-b^2\sum kL/(2G)\). Gauss–Bonnet on the base therefore gives
\[
 I_n=\frac{n\beta b}{G}(1+z^2/2)+(n-2)\frac{\pi b^2}{G}.
\]
The action depends on seam volume data in addition to \((b,\beta,n)\). The genus, gluing lengths and twists are part of the construction. Stationarity at fixed seam volumes leaves core moduli. Equal boundary data by themselves do not establish an order-n permutation symmetry of every interior.

## Neutral exteriors for n ≥ 3 with an extra constraint

Here is a distinct constrained extension which permits Schwarzschild ends. Keep the compact core marked, use **geodesic** cuffs of length \(\beta/\sqrt3\), and use a separate geometric functional only inside the core. Minimize \(J=\int_{\rm core}\sqrt g\,F_{0,ab}F_0^{ab}\) over the class of \(F_0=\omega_2\) with natural boundary conditions. As in the three-form projection argument, exact variations are orthogonal at the product metric by closure of the dual and vanishing normal contraction. Add \(\mu(J-J_*)\) to the vacuum action along with the n surface-volume constraints. At the product metric
\[
 J_*=16\pi^2(n-2),\qquad \mu=b^2/(16\pi G).
\]
Its metric variation supplies exactly the core Maxwell stress above. There is no physical Maxwell field in this variant. The marked hypersurfaces are fixed for the metric variation. Arbitrary smooth changes of their embedding near this solution can equivalently be pulled back to metric changes. At each seam the core K vanishes and the neutral exterior at \(m=b/3\) is umbilic with \(z=1/\sqrt3\), so the junction multiplier is \(-z/(4\pi G b)\). The core Einstein scalar and its GHY integrals vanish. Only the exterior terms remain,
\[
 I_n^{\rm constrained}=2n\beta b/(3G).
\]
For \(\beta=8\pi m\) this is \(4nB\). The core constraint has nonzero multiplier and the seams have distributional stress. This construction demonstrates why specifying the actual constraints is important. It supplies neither a vacuum Einstein solution nor the measure or twist needed for a trace of a density matrix.
