# Reproduction and numerical evidence

## Which computations are independent?

The stationary metric calculation extends an earlier radial solver. The changes include arbitrary-precision factorials, a parity test using total degree and axial type rather than assuming even reflection, vector projections for the mixed spin condition, wider grids, the pole probes and seven extra rows. A rank-15 intermediate harmonic needs factorials beyond a machine integer. [bulk.cpp](metric/bulk.cpp) retains unused exterior routines for ease of comparison. The executed entry point uses no dimensional matching data or response coefficients.

The angular calculation [flow.cpp](metric/flow.cpp) is a new weak evaluation of the horizon equations. It does not import the four-dimensional solver or evaluate the appendix program. The [unspun metric path](DYNAMIC.md) is a separate four-dimensional calculation using the shared linear incident conventions. It constructs its own connection and curvature in the ingoing chart. The target formula and previous results were known. These are separate computational checks with documented shared inputs.

## Stationary four-dimensional calculation

In \((\rho,x,y,t)\) the metric is
\[
 -f e^{2P}(dt-A)^2+(fe^{2P})^{-1}
 [e^{2a}d\rho^2+2L_A d\rho\,dx^A+(\rho^2-1)e^c q_{AB}dx^A dx^B].
\]
The three-dimensional base here is just a parametrization of the four-metric. The code directly computes its inverse, Christoffel symbols and contracted curvature. Four nilpotent bits track the code spin and three tides. For every unordered pair the projected vacuum equations are linear in the unknown radial coefficients. Use harmonics in the angular momentum triangle and a Taylor series through power 5 in \(h=\rho-1\), allowing a simple pole for a spin with electric tide. The mixed zero-spin charge is fixed separately. The grid reconstructs cleared radial polynomials with multiplier \(h^6(2+h)^8\). The coefficient system uses the first ten cleared coefficients. Zero negative powers and a zero last interpolated coefficient are required in the six terminal functionals.

For two varying legs let \(G_{jk}\) be the current built with singletons and pairs. The missing terms involve the linear current of one test against a complementary triple. Let \(S_i\) be the complementary Ricci residual excluding that triple. Use the electric projection \(h\langle dY_i\cdot S_{\rho A}\rangle/\lambda_i\) or the magnetic projection \(-\langle XY_i\cdot S_{tA}\rangle/\lambda_i\) at the cut. For a finite polar triple the singular mixed Ricci constraint gives \(n_i(a/2-P)=-S_i\) with \(n_i=\langle Y_iY_{-m_i}\rangle\). Its boundary pairing is \(2n_i b_i(a-2P)\). For an axial triple with residue \(\alpha\), insertion in \(-f^2[A''+4A'/(\rho^2-1)-\lambda A/(\rho^2-1)]/2\) gives \(n_i(\lambda_i-2)\alpha=-16S_i\). The magnetic pairing is \(-\lambda_i n_i b_i\alpha/4\). Here \(b_i\) is the linear electric area or magnetic shift amplitude. Therefore
\[
 H_i^E=-4b_iS_i,\qquad H_i^B=4\lambda_i b_iS_i/(\lambda_i-2),\qquad
 F_{jk}=G_{jk}+H_j-H_k .
\]
This particular elimination uses the regular polar and simple-pole axial branch of initial. It never divides by the axial dipole eigenvalue. The new derivation in Gaussian null coordinates does not use this elimination.

* The primary grid uses 36 positive radial samples and 11 angular samples, increasing to 43 and 17 on the extension. The angular interpolation integrates even scalar functions in \(x^2\) at rational points with rational \(\sqrt{1-x^2}\). Free radial columns are zero except in the specified charge and pole probes.
* [refine.cpp](metric/refine.cpp) implements the second grid and independent interval accumulation. The 38 or 44 nodes come in pairs \(h=\pm j/26\). Negative samples interpolate the cleared rational expression only. They are not a physical continuation through the horizon. Change the extra angular nodes and use \((3i-7)/13\) for each unpinned free column \(i\). All 39 decompositions change and all final components agree. The two grids test the degree assumption without proving an analytic degree bound for all possible extensions.
* [enclose.hpp](metric/enclose.hpp) lifts individual exact densitized inverse and connection coefficients into 256- and 512-bit Arb before antisymmetric multiplication. It separately lifts Ricci components and harmonic projection factors, and accumulates the angular and cleared radial sums in balls. Each run verifies inclusion of the exact six moments, three boundary terms and three final components per row. All 468 quantities at each precision have absolute radius below \(2^{-80}\) and \(2^{-320}\), respectively, with zero excluded for nonzero results. Exact rational construction and elimination preceding these lifts are trusted. This is not interval linear-system inversion.

The rows marked `edge` report the seed, \(G_{23},G_{31},G_{12}\), the three \(S_i\), the three \(H_i\), then the final fluxes in spectator order. `J` records the projected charge coefficient. The first 39 rows of [bulk.dat](metric/bulk.dat) are ordinary rows, followed by the nine probes with \(q,p\) prepended.

## Horizon calculation

Use the monic harmonic \(Y=s^{|m|/2}P(x)e^{my}\). Starting at \(c_{\ell-|m|}=1\), its coefficients obey
\[
 c_{j-2}={-j(j-1)c_j\over(\ell-|m|-j+2)(\ell+|m|+j-1)} .
\]
The growing electric factor is \((-1)^{\lfloor(\ell-|m|)/2\rfloor}\). The growing axial factor is \(-1/(mP(1))\) for nonzero \(m\), otherwise \(2/P'(1)\). These conventions also specify the odd-reflection modes. In the split orthonormal basis the gradient has entries \((\sqrt{s}Y',mY/\sqrt{s})\). The independent trace-free Hessian components are
\[
 xY'+(m^2/s-\lambda/2)Y,\qquad m(Y'+xY/s).
\]
The dual swaps the entries. At 13 angular nodes the code forms these components and contracts the source in Eq. (6) of [the proof](DERIVATION.md) directly. No use is made of the Hessian integral identity or the proposed signed factor inside this projection. Nodes integrate even polynomials through degree 24 in \(x\). In the scalar invariant with one epsilon, the equivalent solid-harmonic expressions reduce to the bracket moment of degree \(N-1\) after integration by parts. The separate Cartesian STF contraction also checks the integration for each tested mode. In null coordinates \(u=X+iY,v=X-iY,Z\) the inverse metric pairs \(u,v\) with factor 2 and the epsilon Jacobian is \(-2i\). Multinomial groups sum the possible edge assignments. All leg traces are checked.

For an independent power check, contract the linear strain with each second-order strain. In area coordinates the second-order longitudinal term is zero. Integration by parts gives
\(\langle S(XY_i):S(w_{jk})\rangle=\langle XY_i\cdot N_{jk}\rangle\).
Subtract the \(dC\otimes w\) strain term and the inverse-area correction from \(\mathcal A^{-1}\Sigma:\Sigma\). This is evaluated alongside \(\sum\nu_i\theta_i\), not inferred by forcing skew matrix entries. For the original 18 rows the program also checks \(\sum m_iR_i=0\) on the separate initial readings and checks every matched difference against the current.

All operations in the angular path, including the Cartesian comparison, propagate an exact FLINT rational and two Arb balls. The [flow export](results/flow.txt) records 5,991 equality checks, each with inclusion and overlap tests, absolute radii below \(2^{-110}\) and \(2^{-360}\), and exclusion of zero whenever the exact result is nonzero. Exact zeros follow from rational arithmetic. Dynamic 4D outputs are converted from exact rationals for this comparison. The dynamic Ricci solve itself runs over FLINT rationals. A failed assertion invalidates a run.

The `static` fields are the legs, \(T,\tau\), nonzero dipole-free flag, three fluxes and two zero checks. The independent angular sweep uses \((m_1,m_2,m_3)=(a,c-a,-c)\) and rates \((2,-5,3)\) on each allowed \((a,b,c)\) through eight, after sorting equal types. Each \(T\) is checked nonzero. There are 75 EEB and 32 BBB channels. Each `triangle` line contains type plus ranks, \(T\) and \(\tau\). These 107 checks do not increase the count of independent stationary 4D rows.
