# One puncture with arbitrary angular twist

## Statement

Let \(m_0>0\). On the unit product cylinder of [PROOF.md](PROOF.md) choose any smooth real function \(\chi\) on the sphere and take
\[
 \hat K_{xA}=\hat K_{Ax}=(*d\chi)_A,\quad \hat K_{xx}=\hat K_{AB}=0.
\]
Use the positive two-ended solution with equal growing coefficients, with no additional tensor or boosts. The distinguished outermost horizon has area \(4\pi R^2\). In the Euclidean conformal chart set \(J_i=-\langle\chi n_i\rangle\) for the unit position vector n. Then
\[
 M^2\ge R^2/4+|J|^2/R^2.
\]
Equality holds exactly when \(\chi\) is constant, giving Schwarzschild. If \(R^2\ge2|J|\), the right side can be increased by \(0.303 |J|^4/R^6\). The first inequality needs no such assumption. No axisymmetry, parity of \(\chi\), or restriction on higher angular modes is used.

## Proof and normalization

**Tensor and charge.** The trace vanishes, and the divergence equations reduce to \(\mathrm{div}(*d\chi)=0\) and \(\partial_x(*d\chi)=0\). The squared norm is \(S=2|\nabla\chi|^2\). Orient the star so the rotation about unit vector a has dual one-form \(-*d(a\cdot n)\). In the flux integral the factors \(F^{-2},F^{-2},F^4\) from K, normal and area cancel. Integration by parts with \(\Delta(a\cdot n)=-2a\cdot n\) yields
\[
 (8\pi)^{-1}\int K(\eta_a,\nu)\,dA
 =-\tfrac12\langle\nabla\chi\cdot\nabla(a\cdot n)\rangle=a\cdot J.
\]
This is independent of x, including at the throat and the ADM limit. The Euclidean rotations are conformal Killing for g, so the trace-free momentum constraint even gives flux conservation across homologous separators. This is a charge in the specified asymptotic frame. A spacetime axial Killing field is unnecessary. The physical K has the standard \(O(r^{-3})\) decay, and the ADM linear momentum vanishes.

**Geometry and energy.** The comparison, symmetry, strict mean convexity, projection and conserved energy arguments are given in [Section 1 of PROOF.md](PROOF.md). Reflection is used for F. The mixed covariant tensor changes sign under the pullback. With \(U=\langle u^2\rangle\), \(E=\langle|\nabla u|^2\rangle\), \(G=U+4E\), \(y=|J|^2/R^4\), one obtains
\[
 m=2M/R=G+\langle |\nabla\chi|^2u^{-6}\rangle/(3R^4),\qquad \langle u^4\rangle=1 .
\]
Take \(z=a\cdot n\) along J, arbitrary if J vanishes, \(P=(3z^2-1)/2\), \(Q=\langle(1-P)u^6\rangle>0\). By Cauchy–Schwarz
\[
 4|J|^2\le\langle|\nabla\chi|^2u^{-6}\rangle\langle (1-z^2)u^6\rangle
 =\tfrac23 Q\langle|\nabla\chi|^2u^{-6}\rangle.
\]
Thus \(m\ge G+2y/Q\).

**The sixth moment.** The sharp inequality is the n=2 case of [Wang–Zhang, Theorem 3.2, equation (3.3)](https://arxiv.org/pdf/2607.23827#page=9). Here is a direct check of the earlier calculation's particular proof. In \(\mathbb R^4\) write the coordinates as \((t,r\omega)\), \(\omega\in S^2\), \(r>0\). Dividing the Euclidean metric by \(r^2\) gives \(H^2\times S^2\), of zero scalar curvature. For a compactly supported product test function \(\Phi\), the Euclidean function \(\Phi/r\) has the same fourth integral and Dirichlet energy as \(\Phi\) in the product. The extra radial terms integrate to a boundary derivative. Hence the sharp Euclidean Sobolev inequality gives
\[
 \int |\nabla\Phi|^2\ge 4\pi\sqrt{2/3}\,(\int\Phi^4)^{1/2}.
\]
Let \(s=\cosh d-1\) in hyperbolic polar coordinates and \(\Phi=(s+u^{-2})^{-1}\). This uses positive smooth u on the compact sphere. Both \(\Phi\) and its gradient are square integrable and \(\Phi\in L^4\). Radial cutoffs with bounded gradients exhaust the product, justifying the test. The hyperbolic measure after angular integration is \(2\pi ds\) and \(|\nabla s|^2=s^2+2s\). The fourth integral and energy, respectively, are
\[
 \tfrac{8\pi^2}3\langle u^6\rangle,\qquad
 \tfrac{8\pi^2}3(G+\langle u^4\rangle).
\]
Indeed \(\int_0^\infty(s+a)^{-4}ds=1/(3a^3)\) and the same integral with numerator \(s^2+2s\) is \((a^{-1}+a^{-2})/3\). Substituting \(\ell u\) and choosing \(\ell^2=G/\langle u^4\rangle\) gives \(\langle u^6\rangle\le G\langle u^4\rangle=G\).

**The missing quadrupole calculation.** Set \(h=G-1\ge3E\) by sphere interpolation. Clearly \(Q\le3G/2\). To obtain the other bound, write
\[
 u^6=1+\tfrac32(u^4-1)+D,\qquad
 D=(u^2-1)^2(u^2+1/2)\ge0,\qquad \langle D\rangle\le h.
\]
Using \(-\Delta P=6P\), \(\|\nabla P\|_\infty=3/2\), integration by parts gives
\[
 \begin{aligned}
 Q-1&\le-\tfrac32\langle P u^4\rangle+\tfrac32h\\
 &=-\langle u^3\nabla P\cdot\nabla u\rangle+\tfrac32h\\
 &\le\tfrac{\sqrt3}{2}\sqrt{h(1+h)}+\tfrac32 h .
 \end{aligned}
\]
This avoids any assumption that u itself is axisymmetric.

**Strict scalar step.** If \(Q>1\), then \((Q-1)^2<2Qh\). For \(G\ge6/5\), the increasing function \(q+q^{-1}\) on \([1,\infty)\) is at most \(3G/2+2/(3G)<2G\) on the allowed interval. For smaller G let \(s=\sqrt h\). Then \(0<s<1/2\), \(Q-1\le s+3s^2/2\), so \(|Q-1-s^2|\le5s/4\). Squaring gives the desired strict inequality. This overlaps the two earlier regimes and strengthens the equality analysis.

Consequently \(2Qm>Q^2+1+4y\) when \(Q>1\). Completing the square in \(m-Q\) proves \(m^2>1+4y\). For \(Q\le1\), \(m\ge1+2y\). Equality requires \(y=0,G=1\), hence \(E=0\), and the exact energy identity forces \(d\chi=0\). This last implication rules out zero-spin higher multipoles in equality. The scalar argument, through the conclusions y = E = 0, is in [Certificate.lean](lean/Certificate.lean).

**Quantitative part.** For \(0<y\le1/4\) put \(x=\sqrt h/y\), \(s=xy\), and
\[
 Q_* =1+s\left[\tfrac{867}{1000}(1+s^2/2)+3s/2\right]\ge Q.
\]
Both [rational](src/bounds.py) and [Arb](src/bern.hpp) checks establish nonnegativity of
\[
 \frac{[Q_*(1+s^2)+2y]^2-[1+4y+4(303/1000)y^2]Q_*^2}{y^2}.
\]
This is polynomial of bidegree (10,8). Substitute \(x=t/(1-t)\), multiply by \((1-t)^{10}\), and scale \(4y\) to the unit variable. Bernstein coefficients become nonnegative after midpoint subdivisions into four boxes. This covers the full unbounded x range. The zero-spin case follows directly.

**Extension checked.** For smooth x-dependent TT fields with \(\hat K_{xx}=0\), trace-free angular block, \(\hat K_{AB}(0)=0\), even S and \(S_x\ge0\) for \(x>0\), impose the same two-ended asymptotics, e.g. bounded S with bounded derivatives and standard AF decay. Differentiating the equation gives a nonpositive right side for the linearized equation of \(F_x\), so the horizon argument holds. At zero \(S=2|\hat K_{xA}|^2\). Pair the throat one-form with rotations directly in Cauchy–Schwarz, using conserved flux. The mass gains \(\int_0^\infty\langle S_xF^{-6}\rangle dx/12\). The result carries over. Evenness of S alone gives neither the sign of this integral nor the foliation.

## Certified and exploratory tests

At \(m_0=1\) take \(\chi=-3n_z+\epsilon\sqrt{15}(n_x^2-n_y^2)/2\). The dipole fixes the only possible rotation axis and the quadrupole breaks it. Indeed a connected group of isometries of the data acts conformally on the punctured Euclidean chart and fixes both ends. By Liouville rigidity its elements are rotations times dilations. A compact subgroup has trivial dilation factor. Invariance of the metric under a rotation fixes F, so invariance of K would preserve \(d\chi\) and hence the mean-zero part of \(\chi\). These are three-dimensional PDE enclosures, including the ADM coefficient. The radius is shown through \(R^2\).

| ε | M | \(R^2\) | \(R_P=M/\sqrt{R^2/4+1/R^2}\) |
|---:|---:|---:|---:|
| 0 | 1.25042312641005 | 5.50775296393967 | 1.00162124152457 |
| 0.1 | 1.2522 ± 0.000059 | 5.5191 ± 0.000090 | 1.0022 ± 0.000033 |
| 0.2 | 1.2573 ± 0.000022 | 5.553 ± 0.000313 | 1.0040 ± 0.000042 |

The first row is rounded. Here \(\epsilon=e/10\) for the integer e in the input files. The other two give disjoint strict increases relative to pure spin. There is no theorem here ordering all waves relative to pure spin.

[The independent survey](src/survey.py) uses the compactified coordinate and reads mass at infinity, including for varying S. See [survey.log](logs/survey.log). The earlier account gives no exact list of all modes or random seed. I used the seven modes listed in the script, two amplitudes, four spins, and a separate ten-mode central difference check. All 56 sampled ratios rose. All ten second differences at the extreme limit were positive and odd differences were at rounding scale, as predicted by an azimuthal half-period rotation. The axisymmetric three-mode BFGS run returned 1.028787197. No claim of optimality or successful termination follows from printing the last iterate. In 400 new mixed-mode draws the least value was 1.02881905. This different ensemble cannot validate the earlier random minimum. Some coarse high-spin derivative samples are negative even for constant-in-x sources, where the maximum principle proves the exact sign. Such derivative estimates are unreliable.

For localization set \(\chi/J=-3z+f(x)Y_{lm}\) with real unit-rms cosine harmonic and the two Gaussians of the earlier calculation. For \(B=*dY\) and sphere connection D add the angular tensor
\(J f'(D_A B_B+D_B B_A)/(l(l+1)-2)\).
Its divergence cancels the mixed derivative. Its contribution to S is \(4J^2(f')^2|\mathrm{Hess}^{\circ}Y|^2/(l(l+1)-2)^2\). The two resolutions used \((N,L,K)=(58,14,6),(90,22,10)\). For the published tuples at j=100 the ratios from the ADM coefficient are

| \((l,m)\) | \((x_0,w,a)\) | Both resolutions, rounded | Earlier estimate |
|---|---|---:|---:|
| (2,2) | (0.74,0.9,0.5) | 1.02368131 | 1.0236813 |
| (2,2) | (0.8,1.1,0.45) | 1.02458106 | 1.0245810 |
| (3,0) | (0.776,1.108,0.310) | 1.02340226 | 1.0234086 |

All are below 1.02669643 with positive sampled slopes. The third discrepancy may reflect rounded parameters. In the log the final field on each localized row is the diagnostic obtained by omitting the bulk mass term. It is not the ADM ratio. No continuum horizon certificate follows for these rows. A negative slope at one point would break this proof of outermostness, without implying another horizon exists.
