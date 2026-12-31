# The SU(2) defect on the doubled cube

## What must be checked

Fix unit spacing, normalized independent Haar links and weight $\exp(b\operatorname{Tr}U_p/2)$ per positive face. A hat divides by $c_0(b)=2I_1(b)/b$ per face. Period two has distinct parallel links. The numerical proposition here is
$$
D(b)=2\log\widehat Z(2,4,4,4;b)-\log\widehat Z(4,4,4,4;b)
\le0.053393284140\qquad (0.951\le b\le1.01508).
$$
The partition sums include every electric sector. There are 768 and 1536 faces respectively. The normalization cancels. See SU2.md for the detailed layer and trial estimates, TRANSFER.md for the trace and limit argument, and AREA.md for the whole-box propagation and the charged loop inequality. The proof uses the pinned layer identities and rounding estimates listed in SU2.md. SCOPE.md distinguishes the mathematical, computational and formal checks.

Read the long axis of $4\times 2^3$ as time. In the gauge-invariant electric basis the matrix is $M=\sqrt K W\sqrt K$ where $K$ has entries $D_a=\prod_e u_{n_e}$, $u_n=I_{n+1}/I_1$. Here $n$ denotes twice the spin. $W$ is the product of the 24 normalized spatial weights with any of eight magnetic twists. All these real weights are positive. The electric flux is measured by the parity of the labels crossing each of the three cuts. $E=\sum n_e$ is even. The basis at fixed labels consists of the product of normalized Peter–Weyl matrices contracted with orthonormal invariant tensors at the sites.

## Controlling the diagonal under the smoothing measure

Let $u=u_1$, $u\le x<1$ and let $K_x$ be the **unprojected** link product of the positive Poisson kernels with multipliers $x^n$ in SU2.md. One may omit the gauge projection since $Wa$ is invariant. Normalize
$$
 dP_x \propto W(U) W(V) K_x(U,V)\,dU\,dV,
 \qquad H_x=\langle W,K_xW\rangle .
$$
For a shell $A$ and a set of states of energies at least $F$, Bessel's inequality and symmetry give
$$
 \sum_{a\in A,\ E(b')\ge F}D_aD_{b'} |W_{ab'}|^2
 \le (u/x)^F H_x\,\mathbb E_{P_x}\sum_{a\in A}D_a |a(U)|^2 .
$$
In fact $D_{b'}\le (u/x)^F x^{E(b')}$, then the completed squared sum for each $a$ is bounded by the symmetric integral of $(|a(U)|^2+|a(V)|^2)/2$. The following three bounds hold for each fixed label tuple independently, so we can take the least before summing. The third is uniform in $x$ and also gives the limit used for the Parseval option.

1. Split the link Haar projections by site on the two colors of the cube. Write $m$ for the product of invariant multiplicities. Suppress maximal bivalent chains by Schur orthogonality. Each internal singlet cancels one factor $\sqrt{n+1}$, leaving a normalized matrix of the chain holonomy, possibly with duality unitaries. Each even chain can be contracted on its own color at squared cost at most an additional $n+1$ by the Frobenius norm. Apply Cauchy–Schwarz across all odd chains together. This gives $m\prod_C(n_C+1)^{1+[|C|\text{ even}]}$. An isolated cycle contributes $(n+1)^2$. This is the site split used here from vertex construction.
2. Gauge-fix a spanning forest of the occupied links. Restricting to identity on it is an isometry on invariant functions by Haar invariance. The resulting orthonormal set lies inside the full fixed-label Peter–Weyl space on the remaining links. Its evaluation diagonal is bounded by that of this full space, $\prod_{e\text{ off forest}}(n_e+1)^2$. There is no multiplicity factor in this bound.
3. On the compressed graph choose a spanning forest, treating an isolated cycle as one loop. For each chord $C$, select $L_C$ links in that chain so no two share a face. cond.hpp builds the actual conflict sets on the periodic multigraph. Condition on all other link pairs and on $U_e V_e^{-1}$ for the selected links of **one** chord. The original Haar pair measure factors into Haar for $U_e$ and for the relative element. The kernel is now constant on each of these fibers. Each selected variable is independently tilted by the exponential of a linear form in its unit quaternion. There are four incident spatial faces from each copy, so the form has norm at most $8b$, including all signs of the twists. This gives a translate of a central Wilson density. Inversion and multiplication by the fixed intervening links preserve this description of the product, with central part given by convolution. Its multipliers are nonnegative and at most $u_j(8b)^{L_C}$ by the Bessel monotonicity in SU2.md.

For clarity, fix every other chain and write $a$ as a function $A$ of the remaining chain product. It belongs to the matrix coefficient space of label $n$. Translation acts unitarily on this space. In $|A|^2$ only labels $0,2,\ldots,2n$ occur. For the translated product law $\nu$ just derived,
$$
 \int |A|^2 d\nu\le k(n,L)\int|A|^2\,dg,\qquad
 k(n,L)=1+\sum_{j=1}^n(2j+1)u_{2j}(8b)^L .
$$
Here is a direct proof of the coefficient bound. Identify normalized coefficients with matrices in Hilbert–Schmidt norm. Compress multiplication by $\chi_{2j}$ back to label $n$. The product representation contains that label once. With the isometric Clebsch–Gordan inclusion $V_n\to V_n\otimes V_{2j}$ denoted by $I$, the compressed map in the trace convention is $X\mapsto I^*(X\otimes1)I$. It is unital and preserves trace by Schur's lemma and equality at the identity. Inserting $II^*\le1$ in the squared norm proves Hilbert–Schmidt contraction. Hence each nonconstant coefficient costs at most one times the Haar square norm. Equality is possible on the character.

The explicit recoupling check resolves the same map by conjugation spin $k=0,\ldots,n$. Coupling the two $n/2$ legs first to $k$, or moving the $j$ insertion across them, gives the two expressions
$$
 (-1)^{n+k+j}(n+1)
 \begin{Bmatrix} n/2&n/2&k\\ n/2&n/2&j\end{Bmatrix}
 =(n+1)\sqrt{(2k+1)(2j+1)}
 \begin{Bmatrix} n/2&n/2&k\\ n/2&n/2&k\\ j&j&0\end{Bmatrix}.
$$
recouple.py uses the factorial Racah sum and a three-6j contraction with exact rational square roots after normalization. It checks equality, the weighted orthogonality matrix, unit bounds and the constant channel for all 90 entries with $1\le n\le5$. The table is read and the coefficient bound checked again by integer cross products in C++. The independent larger census checks general layer 9j values by signed rational squares.

After one conditional estimate the right hand side is the original expectation of a Haar integral in a fresh dummy holonomy. It no longer depends on the replaced links. Apply the same inequality to the next chord inside that integral using the original $P_x$. This explains why two **different** chords may use neighboring links. After all chords are replaced, gauge transformations can fix all remaining forest products without affecting the Haar integrals. The result is the full Haar norm, one per network. Thus the third bound is $m\prod_C k(n_C,L_C)$ over chords. The code keeps high-cost chains on the forest. The five ceilings used for $u_{2j}(8.16)$ are $0.600,0.225,0.055,0.010,0.002$ by Arb. Products are rounded up at scale $10^6$.

The shell enumerator solves the seven tree parities from the 17 free bits, then adds arbitrary pairs up to energy ten. A singlet requires each incident label at most the sum of the others, so labels through five suffice. Fusion gives 79 grouped rows. For the truncation error with a signed difference of weights the code uses **only** the first two bounds. For the smoothed terms it uses all three. SU2.md gives the energy partition, bipartite high tail, neutral variational estimate and the single-string fourth trace.

## Two auxiliary three-dimensional inequalities

With normalized weights, raising the coupling of every face of a given orientation increases the untwisted partition function weakly. Read one of those axes as time. Only the diagonal electric convolution in that spatial direction changes. Its eigenvalues increase by the Bessel inequalities, so the sandwiched positive transfer increases in operator order. Use eigenvalue monotonicity in the trace. In particular $\widehat Z\ge1$ by starting at zero. This argument also works for anisotropic positive orientation families.

Let $z_i$ be upper bounds for the four twist classes on $2^3$. Reading one axis as time, the two twists containing it insert the two commuting center operations. Fourier inversion gives positive sector traces and summing their squares gives Parseval. Since $\operatorname{Tr}T^4\le(\operatorname{Tr}T^2)^2$ in each sector,
$$
 A_i=(z_i^2+2z_{i+1}^2+z_{i+2}^2)/4,\qquad
 \widehat Z(4,2,2)\le A_0,\quad
 \widehat Z(4,4,2)\le(A_0^2+A_1^2)/2.
$$
The first step keeps the twist on the two untouched axes, and the second projects only the last short direction. The sector traces sum over every unprojected flux. The auxiliary rows from aux.txt give the following upper bounds.

| $b$ | $A_0$ | $(A_0^2+A_1^2)/2$ |
|---|---:|---:|
| 1.03 | 1.030998157079 | 1.031078432631 |
| 1.10 | 1.042477754286 | 1.045240692110 |

We use 1.04 and 1.032 at or below 1.03, and 1.06 at or below 1.10. This also supplies the square-complement estimate in the open trial computation.

## Recovering a loss in the second four-dimensional doubling

The first doubling uses the corrected ring minors described in SU2.md. For the second, the spatial slice is $(4,4,2)$ with untwisted weight $W$, and the sector projection measures the flux through the short axis. Work with $M$ in this slice. In each sector
$$
 (\operatorname{Tr}M^2)^2-\operatorname{Tr}M^4
 =2\|\wedge^2 M\|_{\rm HS}^2
 \ge2\sum_{i<j}|M_{ii}M_{jj}-|M_{ij}|^2|^2 .
$$
Any subset of pairs from a common orthonormal basis suffices. Use the 16 fundamental unnormalized strings $P_i$ winding along the short axis, the 120 products $P_iP_j$, the vacuum and all 96 elementary plaquette characters. These have distinct link supports, and Haar norm one. The string pairs are in the odd sector. The other pairs are in the even sector.

Write $Z=\int W\ge1$. We have $\int W P_i^2\ge Z$, $\int W P_i^2P_j^2\ge Z$ and $\int W\chi_p^2\ge Z$. Indeed $\chi_1^2=1+\chi_2$ in twice-spin labels. Each static adjoint insertion, or pair thereof, gives a trace with the corresponding site representations included in the projection. For a face the adjoint rectangle is nonnegative by the charged transfer in AREA.md. Also
$$
 \int W P_i^2\le D_* =1.032\left(1+3u_2(4.08)^2\right).
$$
Condition on all links other than the two along that string. They share no face. Their two independent tilts have norms at most $4b$. The adjoint trace is bounded by three times the product of their adjoint multipliers.

For $i\ne j$ choose a long separating coordinate with largest cyclic distance $a=1,2$. In its transfer $Q$ the slice is $(4,2)$, $\operatorname{Tr}Q^2\le1.04$ and $\lambda_0\ge1$ by the constant electric vector. Thus the excited square sum is at most $r^2$, $r=0.2$. The top-top term in the string correlation vanishes by center symmetry. For the two mixed terms insert an eigenbasis in $\operatorname{Tr}(P_i Q^a P_j Q^{4-a})$. Cauchy–Schwarz and $\lambda_0^4\langle0|P_i^2|0\rangle\le D_*$ bound them by $(r^a+r^{4-a})D_*$. The double-excited term costs at most $4\operatorname{Tr}Q_{\rm exc}^4\le4r^4$ by Schatten Hölder. Consequently
$$
 |\int W P_iP_j|\le C_a=(r^a+r^{4-a})D_*+4r^4.
$$
There are 64 unordered pairs at maximum distance one and 56 at distance two. Each gives both a string-string and a vacuum-product determinant at least $u^4(1-C_a^2)$ including the electric multipliers.

To bound a plaquette mean, increase just its orientation family by 0.08. There are 32 such faces. Convexity of the **unnormalized** log and the two normalized partition bounds give
$$
 0\le Z^{-1}\int W\chi_p\le p=2\left(u_1(1.10)+\log(1.06)/(32\cdot0.08)\right).
$$
Its determinant with the vacuum is at least $u^4 Z^2(1-p^2)$. All three ceilings are below one. Thus one may subtract
$$
 R_2=u^8\left[4\sum_{a=1,2}N_a(1-C_a^2)^2+192(1-p^2)^2\right],\quad (N_1,N_2)=(64,56).
$$
The coefficient has lower endpoint at least 517.381022106787. This uses a separate analytic estimate for the whole second loss. The imported ring estimate of that same loss is ignored.

## From the computed cells to the periodic state

su2.cpp rounds the log upper at each of 13 nodes upward to a multiple of $10^{-12}$. It interpolates the unnormalized log by convexity and subtracts a tangent lower bound to the face constant. lower.py evaluates the open trial log lower at the left endpoint of each cell, rounded down, valid throughout by normalized monotonicity. See SU2.md for the lower formula. The integer rows in cells.txt cover every real point by closed intervals. Grid.lean checks consecutive pieces of the accepted cover at cap 0.0534. verify.py checks their joins, prefix maxima and equality with the recombination receipts. The last accepted cell ends at 1.01508.

The implication of this cap uses lift.cpp with horizon six. The whole-box recursion gives a uniform excited trace bound for all windows, continued to infinity by the explicit invariant in TRANSFER.md. The common periodic limit, reflection reconstruction and the flux-to-rectangle argument in AREA.md yield the lattice rates in README.md. Nothing in this implication uses the decimation conjecture, Monte Carlo evidence or an Abelian comparison.
