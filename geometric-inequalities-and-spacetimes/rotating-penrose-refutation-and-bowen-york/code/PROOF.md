# From the field equations to certified intervals

[RT geometry](REFUTATION_2512_06918.md) · [all spins and local minimum](BOWEN_YORK_NONMONOTONE.md) · [arbitrary twist](NONAXISYM_THEOREM.md) · [proof failures](BREAKER.md)

## 1. Common one-puncture reduction

Use the background cylinder \(\hat g=dx^2+\gamma\), \(x=\log(r/b)\), \(b=m_0/2>0\). Set \(g=F^4\hat g\), \(K=F^{-2}\hat K\), \(F=\sqrt r\,\psi\). For a trace-free, divergence-free cylinder tensor let \(S=|\hat K|^2\). The vacuum constraint becomes
\[
 F_{xx}+\Delta_0 F-F/4+S F^{-7}/8=0.
\]
For the main class \(S=2|\nabla\chi|^2\), independent of x, smooth and bounded. For pure spin it is \(18J^2(1-z^2)\), \(z=\cos\theta\).

Here is an existence argument which also handles non-polynomial angular data. On punctured Euclidean space use
\[
 -\Delta\psi=B\psi^{-7},\quad B=S/(8r^6),\quad \psi_0=1+b/r .
\]
The lower solution is \(\psi_0\) and the upper is \(\psi_0+\mathcal N(B\psi_0^{-7})\), where \(\mathcal N\) is the positive Newton potential with kernel \(1/(4\pi|p-q|)\). Its density is \(O(r)\) at zero and \(O(r^{-6})\) at infinity. Solve between them on exhausting annuli with Dirichlet value \(\psi_0\), and use interior elliptic estimates and a diagonal subsequence. The bounded remainder has a removable singularity in the Poisson representation and tends to zero at infinity. Uniqueness follows from comparison, adding \(\epsilon/r\) to handle the puncture. Consequently \(\psi=\psi_0+\mathcal N(B\psi^{-7})\), and
\[
 \psi=1+M/(2r)+O(r^{-2}),\qquad
 M=2b+\frac{1}{2\pi}\int B\psi^{-7}\,d^3x .
\]
The expansion differentiates by local scaled elliptic estimates. Thus the mass used here is ADM energy. The data are maximal, both ends are AF, and \(K=O(r^{-3})\) in Cartesian components at the chosen end.

Uniqueness gives reflection symmetry \(F(-x)=F(x)\), since both prescribed growing coefficients are \(\sqrt b\). On \(x>0\), \(F_x\) has boundary value zero at zero, is positive sufficiently far out, and solves the linearized equation with potential \(-1/4-7S F^{-8}/8<0\). It is strictly positive by the strong maximum principle. Coordinate spheres have vanishing tangential K trace in this class and \(H=4F_x/F^3\). The maximum-contact argument excludes any other closed bounding MOTS or minimal surface reaching the exterior. Projection onto the throat is length nonincreasing there and has degree one for an enclosing separator, with orientations summed over components. The throat minimizes area among all such enclosures.

Write \(\langle\cdot\rangle\) for round probability average. Multiply by \(F_x\) and integrate to obtain
\[
 \mathcal H=\left\langle F_x^2/2-|\nabla F|^2/2-F^2/8-SF^{-6}/48\right\rangle,
 \qquad \mathcal H'=-\langle S_xF^{-6}\rangle/48 .
\]
At infinity the cross term between \(\sqrt r\) and \(M/(2\sqrt r)\) gives \(-M/4\). Thus with \(f=F(0)\), \(R^2=\langle f^4\rangle\), \(u=f/\sqrt R\), \(E=\langle|\nabla u|^2\rangle\), \(U=\langle u^2\rangle\), \(m=2M/R\), we have
\[
 \langle u^4\rangle=1,\qquad
 m=U+4E+\frac{\langle S u^{-6}\rangle}{6R^4}.
\]
In particular \(m=U+4E+2y\langle W u^{-6}\rangle\) for pure spin, \(W=1-P_2\), \(y=J^2/R^4\). For \(J\ne0\)
\[
 C=(m^2-1-4y)/(4y^2).
\]
We use \(M\) for energy and \(R=\sqrt{A/(4\pi)}\). In the RT document m instead denotes the spacetime mass parameter.

## 2. Why a finite grid can prove a uniform estimate

Each proposed decimal represents the exact real number written, enclosed anew by Arb on input. The proposal algorithms are outside the error argument. Composing a degree d polynomial with cosine gives a trigonometric polynomial with second derivative bounded by \(d^2\) times its sup norm by Bernstein's inequality. At an extremum the first derivative vanishes, also at cosine endpoints. With nearest grid angle at distance at most h, the global absolute maximum is at most the sampled one divided by \(1-e\), \(e=d^2h^2/2<1\). Apply along successive coordinates for a product of factors. A lower bound is the sampled minimum minus \(\sum e_i\) times the global absolute bound, by the same one-variable estimate applied to successive minima. The mid-angle grid on \([0,\pi]\) uses \(h=\pi/(2n)\), on \([0,\pi/2]\) half that. Half grids require the reflection justifying extension. For waves, first take the supremum or infimum over the full azimuth interval. The paired reflection maps every omitted negative-z point to one with positive z and the same value. Equivalently, the missing half of the z grid is supplied by the reflected azimuth nodes. This argument needs no evenness in z at fixed azimuth.

## 3. RT certificate

In the original angular gauge put \(p=\epsilon P_\ell\), \(N=\langle e^{2p}\rangle\), \(\rho=2e^q/N\) for mass one. The exact equation and ratio are
\[
 \Delta_0q-1-\ell(\ell+1)p+e^{2p-q}=0,\qquad
 A/(16\pi)=\langle e^{2p+2q}\rangle/N^3 .
\]
Read the degree-48 Legendre proposal \(q_*\). All three exponential arguments are bounded by \(B=2\epsilon+2\sum|c_j|<3\). Replacing each exponential by its order-32 Taylor polynomial costs at most \(T=e^BB^{33}/33!\). For the residual, add T to the absolute maximum of the actual node residuals, apply the degree-1536 grid factor and add T again. Call the result D. The shifts \(q_*\pm\delta\), \(\delta=2De^B\), bracket the solution. Indeed \(e^\delta<2\) ensures the derivative magnitude on the entire shifted strip is at least \(e^{-B}/2\). This avoids the one-sided linearization problem with simply dividing by the unshifted derivative in the earlier calculation. For both integrals the positive 769-point Gauss–Legendre average integrates the Taylor polynomial exactly. Allow \(2T\) in each integral, and multiply the area by \(e^{[-2\delta,2\delta]}\). See [verify.cpp](src/verify.cpp), function `rt`.

## 4. Finite spin and genuine three-dimensional twist

Set \(m_0=1\), \(s=\tanh(x/2)\), \(D=1-s^2\), \(U_c=\psi/(1+b/r)\). Then \(F=\sqrt{2/D}\,U_c\), \(U_c(\pm1)=1\), and the operator is
\[
 L=\partial_s^2+4D^{-2}\Delta_0,\qquad
 LU_c+(S/32)D^2U_c^{-7}=0.
\]
The candidate is \(V=1+cD+D^2H\), expanding H in \(T_{2i}(s)\) and angular eigenmodes. The first entry of the monopole column is c and the remaining entries shift down by one. The polynomial residual is
\[
 B_*=V^7 LV+(S/32)D^2 .
\]
For a mode of degree l and \(T=T_{2i}\), the radial factor in \(L(D^2TY_l)\) is
\[
 (8s^2-4D-4i^2D-4l(l+1))T-7DsT'.
\]
The prime means differentiation with respect to s. The c term contributes \(-2c\). Only regular polynomials are evaluated, even at the compactified endpoints.

* Pure spin uses N rows and Legendre modes through \(2L_0\). Degrees for V are at most \((2(N+1),2L_0)\). Use half grids of \((12(N+1),12L_0)\).
* Waves use \(\chi=-3z+\alpha(1-z^2)t\), \(t=\cos2\phi\), \(\alpha=e\sqrt{15}/20\), \(e=1,2\). With \(q=1-z^2\), \(d=qt\), \(S/2=9q+12\alpha zd+4\alpha^2(q-d^2)\). The angular basis is \(P_l^{2k}(z)T_k(t)\) with \(l\equiv k\bmod 2\), so \((z,t)\mapsto(-z,-t)\) preserves the polynomial. Even associated order makes the z dependence polynomial. Degrees for V are at most \((2(N+1),L,K)\). Use \((12(N+1),6L,12K)\) nodes, half grids for s and z and a full grid for t. See [wave.hpp](src/wave.hpp).

In both cases the degrees for \(B_*\) are at most eight times those for V. Use Section 2 to certify \(V\ge v_0>0\) and \(\epsilon=\|B_*\|_{\rm bound}/v_0^7\). The inverse seventh power decreases, so the error equation has nonpositive zeroth order coefficient. Since \(LD=-2\), comparison on the interior with zero endpoint differences gives \(|U_c-V|\le\epsilon D/2\). A violating maximum would occur away from both singular endpoints. The exact ADM coefficient and area therefore obey
\[
 |M-(1+4c)|\le2\epsilon,\qquad R^2=4\langle U_c(0)^4\rangle.
\]
For a fixed shift the fourth power is polynomial. The two constant shifts give pointwise lower and upper bounds, so positive quadrature on the interval-valued function encloses both integrals. For pure spin use the positive half of the \(4L_0+2\) Gauss rule. For waves use \(2L+1\) Gauss nodes in z and the cosine average over \(12K\) mid-angles, exact through degree \(4K\) in t. All shifts are smaller than the positive floors.

## 5. Infinite-spin certificate

Normalize \(|J|=1\). For a degree-64 even Legendre polynomial P, check \(g_-=c_0-\sum_{k>0}|c_k|>1\) and \(g_+=c_0+\sum_{k>0}|c_k|<2\). Bound the degree-512 polynomial
\[
 P^7(\Delta_0P-P/4)+9(1-z^2)/4
\]
by the half-grid rule and divide by \(g_-^7\) to give \(\epsilon\). The sphere equation has derivative in the unknown at most \(-1/4\), so \(P\pm d\), \(d=4\epsilon\), are positive ordered barriers for the exact solution G. Integrate the fourth powers with the 130-node Gauss rule. Orthogonality gives
\[
 T=\langle |\nabla P|^2+P^2/4\rangle
 =\sum_l\frac{l(l+1)+1/4}{2l+1}c_l^2
\]
with l the actual even degree. Multiplication by P and integration imply
\[
 \left|\langle(1-z^2)G^{-6}\rangle-4T/9\right|
 \le 4g_+\epsilon/9+6d/(g_--d)^7 .
\]
The exact limiting mass is six times the average on the left, by the sphere equation and the conserved integral. This verifies the limiting observables without differentiating an approximate function as if it were the exact solution.

## 6. What is formal

[Certificate.lean](lean/Certificate.lean) checks real-number implications, including the two contradictions, the two twist regimes and equality implications, the small-spin coefficient and comparison of endpoints. Hypotheses encode the analytic inputs. The Arb verifier, [exact rational checks](src/bounds.py), and the proofs of the field equations, extension, variational and regularity statements are separate from the Lean kernel. Neither agreement across hosts nor mutation failures certify an unformalized hypothesis.
