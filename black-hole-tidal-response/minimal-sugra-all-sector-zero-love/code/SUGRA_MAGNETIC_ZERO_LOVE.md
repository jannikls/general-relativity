# Static channels of the nonextremal magnetic star

Let \(0<s<b,\ r\ge b,\ F=1-s/r,\ G=1-b/r,\ D=(r-s)(r-b),\ a=(b-s)/2,\ x=(2r-s-b)/(b-s)\). Write \(c=\cos\theta,\ U=1-c^2,\ L=\ell(\ell+1)\). Work at zero frequency and zero circle momentum in the two-derivative theory. The circle has period \(4\pi b^{3/2}/\sqrt{b-s}\). This follows by using the proper radius \(2b\sqrt{(r-b)/(b-s)}\) to leading order. Take

\[
 ds^2=-Fdt^2+Gdy^2+dr^2/(FG)+r^2(dc^2/U+U d\phi^2),\qquad
 {\cal F}=-p\,dc\wedge d\phi,\quad p^2=3bs/4 .
\]

## Action and reduction to radial operators

In units of the common gravitational prefactor, use
\[
 R\star 1-2{\cal F}\wedge\star{\cal F}
 -\frac{8\lambda}{3\sqrt3}{\cal A}\wedge{\cal F}\wedge{\cal F}.
\]
Varying the last term gives three equal bulk terms by integration by parts. The kinetic term gives \(-4\delta{\cal A}\wedge d\star{\cal F}\). Thus \(d\star{\cal F}+2\lambda {\cal F}\wedge{\cal F}/\sqrt3=0\). Trace reversal in five dimensions gives
\(R_{ij}=2{\cal F}_{ik}{\cal F}_j{}^k-g_{ij}{\cal F}^2/3\).
Use the orientation for which the density equation is
\(\partial_i(\sqrt{|g|}{\cal F}^{ij})+\lambda [jiklm]{\cal F}_{ik}{\cal F}_{lm}/(2\sqrt3)=0\), with symbol \([tyrc\phi]=1\). Reversing the orientation exchanges the two signs of \(\lambda\).

For a zonal harmonic write \(J=Y_c,\ (UJ)_c=-LY\). The magnetic amplitudes are
\(h_{t\phi}=pwUJ,\ h_{y\phi}=\sqrt3 zUJ,\ \delta A_t=vY,\ \delta A_y=\sqrt3p qY\).
Rotations span every azimuthal component of the same irreducible harmonic. The vector harmonic here is coexact. An exact radial-angular shift can be fixed by the two Killing-coordinate gauge functions, with the longitudinal constraint removing its curl. Equivalently, on reducing on the two Killing directions there are three base one-forms, dual to three potentials, three components of the Killing metric and two Maxwell potentials. Three-dimensional Einstein gravity has no independent local polarizations. The two coexact metric shifts and two Maxwell potentials above account for four modes. The other four appear below. This count excludes monopole changes, dipole rotations and gauge solutions.

`src/tensor.py` forms the inverse variation \(-g^{-1}hg^{-1}\), differentiates the coordinate Christoffel formula and contracts
\(\partial_k\Gamma^k_{ij}-\partial_j\Gamma^k_{ik}+\Gamma^k_{kl}\Gamma^l_{ij}-\Gamma^k_{jl}\Gamma^l_{ik}\) to first order. The trace variation vanishes here. The determinant density is \(r^2\). For example the linear \(t\) fluxes are \(-r^2Gv'Y\) and \(-U(v+p^2w/r^2)J/F\). The CS density contributes \(4\lambda p^2 q'Y\). The following are the only four equations, after stripping the factors in [the tensor log](logs/tensor.log).

\[
\begin{aligned}
 E_w&=-r^2Dw''-br(r-s)w'+(3bs+Lr^2-2rs)w+4r^2v,\\
 E_z&=-r^2Dz''-sr(r-b)z'+(3bs+Lr^2-2rb)z+3bsr^2q,\\
 E_v&=(r-s)\{3\lambda bs q'-[r(r-b)v']'\}+L(3bsw/(4r)+rv),\\
 E_q&=(r-b)\{[r(r-s)q']'-4\lambda v'/3\}-L(z/r+rq).
\end{aligned}
\]
For \(E_w,E_z\) the factors are \(pUJ/(2r^4),\sqrt3 UJ/(2r^4)\). For \(E_v,E_q\) they are \(Y/(r-s),\sqrt3pY/(r-b)\). The background passes separately. Angular differentiation uses only the harmonic equation, with \(L\) indeterminate throughout.

## Four intertwiners and completeness

Let \(P\) solve \((DP')'=LP\), with prime denoting **r** differentiation. To specify all sixteen formulas concisely put \(u=r-s,\ j=r-b,\ h=b-s,\ H=DP'/L\). The rows in \((w,v,z,q)\) order are

\[
\begin{aligned}
1:\quad&
 \frac{6}{Lbsr}[u(rs+bs-br)P+(Lrs+hu)H],\
 \frac{3}{2r}[uP-3hH/b],\\
&\frac{3}{Lbr}[j(2br-bs-2rs)P-(Lbr+2jh)H],\
 -jP/(br),\\[2pt]
2:\quad&
 2uH/(bsr),\ u((b+2s)r-3bs)P/(2bsr^2),\
 jH/(br),\ j((2b+s)r-3bs)P/(3b^2sr^2),\\[2pt]
3:\quad&
 -6u(P-H/r)/(bs),\ -3LH/(2br),\
 3j(P-H/r)/b,\ LH/(bsr),\\[2pt]
4:\quad&
 -2u[(br-bs+rs)P-(b+s)H]/(b^2s^2r),\
 -LH(3br-3bs+rs)/(2b^2sr^2),\\
& jP/(br),\ LH(3b-2r)/(3b^2sr^2).
\end{aligned}
\]

The four equations for each row vanish at \(\lambda=1\) modulo the scalar equation and its first derivative. [The generator](src/families.py) clears denominators and constructs explicit polynomial multiples of both relations. The rank test in [rank.py](src/rank.py) gives a separate upper bound of four for generic Laurent maps of the indicated degrees.

Let \(A(n)\) have these rows' leading coefficients for \((w/r,v,z/r,q)\), using \(P\sim r^n\) and \(L=n(n+1)\). Multiplying rows successively by \(2bs(n+1)^2,6b^2s(n+1),2bs(n+1),6b^2s^2(n+1)\) gives the polynomial matrix in [Full.lean](lean/Full.lean). Its determinant is \(432n^2s(s-b)^4(n-1)(n+1)^2\). Consequently
\[
 \det A(n)=\frac{3n^2(n-1)(s-b)^4}{b^6s^4(n+1)^3}.
\]
Both \(n=\ell\) and \(n=-\ell-1\) are nonsingular for \(\ell\ge2\). Thus the regular Legendre functions and the decaying \(Q_\ell\)'s supply eight independent solutions of the four second-order equations on the open exterior.

At the cap \(P_\ell\) is analytic. Both circle components vanish as \(r-b\), exactly the factor required by smoothness of a polar one-form. In \(Q_\ell\) the coefficient of \(\log(r-b)\) is \(-P_\ell/2\). Differentiating adds meromorphic terms while the log coefficient is still the corresponding regular row times \(-1/2\). Smoothness requires the whole analytic log coefficient to vanish, including all its Taylor coefficients. Source invertibility forces every \(Q\) multiplier to vanish. The same row factors give the static regular branch when the outer endpoint is \(s>b\), with the collapsing time direction handled in ingoing coordinates.

## Finite part

For degree \(\nu\), the two large-\(x\) coefficients of \(P_\nu\) follow from the hypergeometric connection formula or the two Frobenius branches at infinity. Their ratio is
\[
 C(\nu)=2^{-2\nu-1}\frac{\Gamma(-\nu-1/2)\Gamma(\nu+1)}
 {\Gamma(\nu+1/2)\Gamma(-\nu)}.
\]
The reciprocal gamma factor has a simple zero at each nonnegative integer. The other factors are finite there. In the row convention the response is \(a^{2\nu+1} C(\nu) A(\nu)^{-1}A(-\nu-1)\). No matrix pole cancels this zero. Independently, all entries of the regular rows in normalized variables are Laurent polynomials ending at or above \(r^{-2}\). The tail would start at \(r^{-\ell-1}\). There is neither a log nor a finite tail in any of the sixteen entries. Analytic continuation separates branches under nonsingular analytic changes of frame. An arbitrary finite contact redefinition of the response is outside this convention.

## Electric and mixed Killing metric modes

Write the diagonal Killing metric as \((-e^{2A},e^{2B})\), put \(\sigma=A+B,\ \delta=A-B\) and let the spatial metric be \(e^{-2\sigma}\gamma\). Removing the Laplacian boundary term in the reduced curvature gives kinetic terms \(-(\partial A)^2-(\partial B)^2-(\partial\sigma)^2\). Dualizing the spatial Maxwell field by \(d\chi=e^{2\sigma}\star_\gamma{\cal F}\) gives the target metric
\[
 \tfrac12 d\delta^2+\tfrac32 d\sigma^2-2e^{-2\sigma}d\chi^2 .
\]
The CS source is absent because the two-forms are spatial. The background has \(\gamma=dr^2+Dd\Omega^2,\ \chi'=p/r^2\). The harmonic parameter \(\tau=\delta=\tfrac12\log[(r-s)/(r-b)]\) has \(\tau'=-a/D\). Use frame components \((d\delta,d\sigma,2e^{-\sigma}d\chi/\sqrt3)\) and set
\(C=((s+b)r-2bs)/(2ar),\ H=2p\sqrt D/(\sqrt3 ar)\).
Here \(C^2-H^2=1\). The tangent \((1,-C,-H)\) has norm squared 2. Two parallel orthogonal normals are \((-3,-C,-H)\) and \((0,H,C)\). The last two coordinates have curvature \(-2/3\), giving Jacobi potentials \(0\) and \(a^2/D\) in the radial divergence equation for the normals.

For clarity fix angular trace gauge \(\delta\gamma_{AB}=2D kY\,\Omega_{AB},\ \delta\gamma_{rA}=0\). The trace-free angular equation sets \(\delta\gamma_{rr}=0\) for \(\ell\ge2\). A tangent displacement \(T\) sources the radial-angular and angular trace equations
\[
 k'=2aT/D,\qquad (L-2)k=2a(T'+D'T/D).
\]
Their consistency gives \((DT')'=(L+4a^2/D)T\). The fourth, off-diagonal mode \(h_{ty}=G\varphi Y\) obeys \(((r-b)^2\varphi')'=L(r-b)\varphi/(r-s)\).

The three displacements in the displayed frame are the first normal times \(P\), the second normal times \(\sqrt3p\sqrt D\,P'\), and the tangent times \(T=DP''\), with \(k=2aP'\) only for the tangent. The fourth uses \(\varphi=(r-s)P'\). To reconstruct the spatial potential use
\[
 \delta A_\phi=UJ\, [r^2(\delta\chi)'+2p(k-\delta\sigma)]/L .
\]
[Direct substitution](src/electric.py) checks all Einstein and Maxwell components with symbolic \(L\), including the density variation and the duality relation. The cap condition \(3\delta\sigma-\delta\delta=0\) holds there because \(T(b)=0,\ C(b)=1\) and \(H\sqrt D=O(r-b)\). The off-diagonal mode carries a factor \(G\). The same log argument excludes all irregular partners. The associated orders are \(0,1,2,1\). Their leading derivative multipliers are proportional to \(1,n,n(n-1),n\) in an invertible frame. They are nonsingular on both branches. The connection zero therefore applies to all four modes. These results concern static response only.
