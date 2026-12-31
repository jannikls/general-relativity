# Duality, exact constructions and formal boundary

## A finite interpolation proof from the measures

Let \(K_z(s)=z/(s+z)\) and \(d=1+\int K_z\,d(P-N)\). The Lean modules use finite positive measures on the real line with almost-everywhere support conditions. Jordan minimality is unnecessary. Consider the absolute bound \(|d(z)|\le C z^{-\gamma}\) on \(z\ge1,\ \gamma>0\). Set
\[
 a=\max(1,18C)^{1/\gamma},\qquad n=\left\lfloor c/\sqrt{2a}\right\rfloor .
\]
Then \(|d|\le1/18\) for \(z\ge a\). Define weights \(w_{nj}=(-1)^j(n!)^2/((n-j)!(n+j)!)\) for \(0\le j\le n\). Define \(S_n f=f(0)+2\sum_{j=1}^n w_{nj} f(j)\). For \(s>0\),
\[
 S_n\!\left(j\mapsto{s\over s+2aj^2}\right)
   =\prod_{j=1}^n {2aj^2\over s+2aj^2}.
\]
This is interpolation at the squares. The formal proof uses the weight recursion \(w_{n,j+1}=-w_{nj}(n-j)/(n+j+1)\), telescoping \(S_n1=0\) for positive n, and a recursion in n. It proves \(|w_{nj}|\le1\) too.

Multiply by \(K_a(s)\) and integrate against \(N-P\). The origin term becomes \(1-d(a)\), and each positive-j input becomes
\[
 U_j={d(a)-d(2aj^2)\over 2j^2-1}.
\]
Indeed \(K_{2aj^2}-K_a=(2j^2-1)K_a\,s/(s+2aj^2)\). The total absolute nonzero contribution is at most \(\sum_{j\ge1}2/[9(2j^2-1)]\le4/9\) by comparison with \(4/[9j(j+1)]\). The signal is at least \(1-1/18-4/9=1/2\). The integrand after interpolation is nonnegative as a function of s, so the positive spectrum can only lower this signal. For \(s\ge c^2\) it is at most \(2^{-n}\). Thus
\[
 \boxed{W\ge 2^{n-1}\ge \tfrac14\exp\!\left({c\log2\over\sqrt{2a}}\right).}
\]
Only N needs the gap. This proof includes \(n=0\) and needs no UV mass normalization. Any uniform tail bound \(1/18\) suffices. For \(C=\gamma=1\) the displayed rate is \((\log 2)/6\), strictly weaker than π.

For complex terms the identity extends rationally in s. Use \(n=\lfloor c/\sqrt{6a}\rfloor\) and \(c^2\ge 2a\). Then \(|K_a|\le1\) and \(2aj^2/|s+2aj^2|\le1/2\) on the exterior disk. The triangle inequality gives \(W+\sum|r_j|\ge2^{n-1}\). This extension is on paper.

## Exact real rational dual

For the gapped, zero UV limit case let \(\nu=-\mu\). Then \(\nu(1)=1,\ d(z)=\int s/(s+z)\,d\nu(s),\ 2W=1+\|\nu\|\). For distinct positive nodes \(z_1<\cdots<z_m\), set \(a_j=\sqrt{1+z_j/L}\), \(x=\sqrt{1-s/L}\),
\[
 B(x)=\prod_j{a_j+x\over a_j-x},\quad
 D(s)={B+B^{-1}\over2},\quad D_0=D(0).
\]
The even function of x is rational in s. On \(s=L(1+y^2)\), \(D=\cos(2\sum_j\arctan(y/a_j))\), hence \(|D|\le1\). There are \(m+1\) alternating extrema counting the two endpoints. It maximizes \(D(0)\) among rational functions with this denominator and numerator degree at most m under that norm bound. Otherwise scale a competitor down to match at zero and subtract. Alternation gives m further roots, impossible for the numerator. The last extremum at infinity can be replaced for sign purposes by a sufficiently large finite point. This is a fixed-pole Chebyshev extremum, distinct from optimizing a penalty for the UV band.

Residues at \(s=-z_j\) give
\[
 D(s)=D_0+\sum_j u_j{s\over s+z_j},\qquad
 u_j=-{2L a_j^2\over z_j}\prod_{k\ne j}{a_k+a_j\over a_k-a_j}.
\]
The signs alternate, starting negative. Integrating gives the certified positive-band inequality for \(z_j\ge1\)
\[
 \boxed{\quad W\ge {1+D_0-\sum_{j\ {\rm odd}}|u_j|\, C z_j^{-\gamma}\over2}.\quad}
\]
For the absolute band charge all terms. For odd m, \(D(\infty)=-1\), so \(\sum u_j K_{z_j}=-1-D(s)\in[-2,0]\) and \(-\sum u_j=1+D_0\). This gives the same positive-band conclusion directly from the signed measure without normalizing its total. The Lean finite dual uses this sign convention. The even numerical meshes use the mass sum rule.

## Supplying the sharp-rate meshes on paper

This section proves the precise hypothesis named `MeshSupply` in Sharp.lean. Fix \(0<r<\pi\) and choose \(d_0>\pi/2\) with \(\pi^2/(2d_0)>r\). Set \(\Delta=d_0/c,\ m=2\lceil c^2\rceil+1,\ t_j=j\Delta,\ z_j=L\sinh^2 t_j\). Thus \(z_1\ge d_0^2>1\). Write \(P_k=\prod_{j=1}^k\coth(j\Delta/2),\ A=P_m^2=B(1)\). Then
\[
 c^{-1}\log A\to {2\over d_0}\int_0^\infty\log\coth(t/2)\,dt={\pi^2\over2d_0}.
\]
The integrand is decreasing, integrable with a logarithmic singularity, and the far endpoint tends to infinity. Expand in positive odd exponential modes to obtain \(2\sum_{k\ {\rm odd}} k^{-2}=\pi^2/4\). Since \(D_0=(A+A^{-1})/2\), the gain exceeds \(e^{rc}\) eventually.

For the charge, factoring sums and differences of coshes gives
\[
 {|u_j|\over A}={2\cosh t_j\over 1+\cosh t_j}
 {P_{m+j}P_{m-j}\over P_m^2}.
\]
Indeed the two factors from each \(k\ne j\) are \(\coth((k+j)\Delta/2)\) and \(\coth(|k-j|\Delta/2)\) in modulus. Cancel the missing k equal to j against the explicit prefactor. The P ratio is a product over \(1\le i\le j\) of
\(\coth((m+i)\Delta/2)/\coth((m-j+i)\Delta/2)\).
Each ratio is at most one and tends to one for fixed j as \(m\Delta\to\infty\). With \(z_j\ge d_0^2j^2\), dominated convergence gives
\[
 {\sum_{j\ {\rm odd}} |u_j|/z_j\over 1+D_0}\ \longrightarrow\
 {2\over d_0^2}\sum_{j\ {\rm odd}}j^{-2}={\pi^2\over4d_0^2}<1 .
\]
Half the limiting slack is an admissible b. Extend the finite arrays by zero outside their indices and shift the indexing to start at zero. This supplies every quantifier of the rational-function hypothesis. Together with the explicit sine upper trial this is an independent proof of the π rate. It does not resolve the prefactor on its own.

## Exact matching at fixed c as a limit of moment problems

Here is a precise construction of an extremal measure if an elementary finite-c formula is unnecessary. It applies to either sign band. Compactify the support with \(q=L/s\in[0,1]\), including infinity at zero. List a countable dense sequence of distinct constrained positive momenta \(z_i\) unbounded above. Put \(f_i(q)=L/(L+qz_i)\) and denote the required interval by \([l_i,h_i]\). For each m solve
\[
 V_m=\min \{\|\nu\|:\nu(1)=1,\ l_i\le\nu(f_i)\le h_i,\ i\le m\}.
\]
This equals the finite dual supremum of
\[
 \alpha+\sum_{i=1}^m \min(\beta_i l_i,\beta_i h_i),
 \qquad |\alpha+\sum_{i=1}^m\beta_i f_i(q)|\le1\quad(0\le q\le1).
\]
Indeed the unit variation moment body is the convex hull of \(\pm(1,f_1,\ldots,f_m)\). It is compact, symmetric and full dimensional by partial fractions. Separate any smaller dilate disjoint from the target box, normalize its supporting functional, then take the limit. The bounded denominator permits a polynomial sign test on the full compact interval. A primal minimizer can be taken on at most \(m+1\) signed atoms by Carathéodory on the supporting face. Where a dual optimum is used, these atoms have the corresponding signs at unit contacts, and active moment coefficients force the respective endpoints.

The values are nondecreasing and are bounded by a feasible trial. For any fixed \(c,C>0\) and \(0<\gamma\le1\), one may use the full-axis squared sinc lift with \(b\) replaced by \(b C^{-1/(2\gamma)}\). Extract a weak-star cluster point of the minimizing atomic measures. Continuity in z extends the dense constraints to the ray, so dominated convergence at infinity forces **zero signed atom at q zero**. Push back by \(s=L/q\) and negate to obtain \(\mu_*\). Lower semicontinuity of variation and finite restriction in the other direction give exactly
\[
 W_{\min}=(1+\lim_m V_m)/2=(1+\|\mu_*\|)/2 .
\]
Thus a matching optimizer exists, characterized by a constructive limit. For a single selection, successively choose subsequences approaching the liminf of each monomial moment and diagonalize. Bounded variation and polynomial density then determine the selected limit uniquely. No uniqueness across all selections or elementary pole list is claimed. This argument also applies to the all-positive-z band by taking nodes dense there. In contrast, the table uses explicit feasible dual functions and upper measures, not the full limit optimization.

## Formal coverage

| File | Result |
|---|---|
| [Mesh.lean](Mesh.lean) | Weight recursions, interpolation identity, product sign and geometric decay |
| [Spectral.lean](Spectral.lean) | Actual measure integrals, monotonicity, local kernel, divided differences, transfer and suppression |
| [Price.lean](Price.lean) | Summability, signal, dyadic bound, floors, unconditional exponential and power-law theorems |
| [Sharp.lean](Sharp.lean) | Finite continuous-measure dual, exponential absorption and exact sub-π lower rates conditional on the explicit rational mesh supply |

The four files have 60 named theorems. [Axiom inventory](evidence/lean/axioms.log) and [mutations](evidence/lean/mutations.tsv) accompany the sources. The mesh supply is a proposition passed as a hypothesis, never an added axiom. Lean does not prove its construction, the contour arguments, the full derivative identity, the fractional type characterization, the complex extension or any assertion about physical unitarity.
