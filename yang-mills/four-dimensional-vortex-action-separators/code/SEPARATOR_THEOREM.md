# A classical separator with fixed transverse flux

Write $N=L_T\ge2$ for the small side and $n$ for the number of colors. Use periodic links on $L_1\times L_2\times N\times N$ and a central plaquette multiplier $w$. One unit through a plane means one marked plaquette in each parallel copy, always at the same two coordinates. Set
$$
S_g=\sum_p(1-\operatorname{Re}\operatorname{tr}(w_pU_p)/n),\qquad
\Delta S=\min S_{12+34}-\min S_{34}.
$$
The second minimum keeps the transverse twist. For signs use $1-w_pU_p$. Add the matter action below before minimizing. The Boltzmann factor is $\exp(-\beta S)$, so $\kappa$ is **inside** the action. If the hopping coefficient in the exponent is $\kappa_H$ independent of $\beta$, substitute $\kappa=\kappa_H/\beta$ throughout. All bounds below concern bare lattice actions.

## Theorem

With one fixed primitive 34 flux and a primitive 12 twist, the following statements hold. Take $\kappa>0$ in the frozen-frame model. The entries compare the two sector minima, each minimized separately.

| Theory | Classical excess for every $N$ | Plane sizes |
|---|---:|---|
| Pure SU(2) | $0\le\Delta S<9.87617$ | both sides at least $\lceil4.8N\rceil$ |
| Pure SU(3) | $0\le\Delta S<4.38754$ | both sides at least $\lceil7.2N\rceil$ |
| Pure SU($n$), $n=2,3$ | $0\le\Delta S<4\pi^2/n^2$ | sides $N,(n-1)N$ |
| $\mathbb Z_2$ | $\Delta S=2N^2$ | any sides at least 2 |
| SU(2) with two frozen orthonormal adjoints | $2\min(1,\kappa)N^2\le\Delta S\le2N^2$ | any sides at least 2 |

The sizes in the first two rows are periodic thresholds. At exactly the support diameter the center may have no translation freedom inside a fixed wall. To use the full translation average in a fixed cell, allow **one extra lattice spacing** in each direction, so the sufficient sizes are $\lceil4.8N\rceil+1,\lceil7.2N\rceil+1$. On a periodic plane the table as printed applies directly, by periodizing the disjoint interiors of the support discs and allowing a disc to cross the chosen seam. The smaller profiles give flat walls in $4N,7N$ cells with slightly higher action. The third row is a periodic constant-curvature construction. On a square $N^4$, the same formula with equal areas instead gives the SU(3) bound $5\pi^2/9$. See [the constructions](SU2_SU3_BPS_VORTEX.md).

The comparison is asymptotic in $N$ at fixed positive hopping. For example, the SU(2) cap $9.87617$ alone does not beat $2N^2=8$ at $N=2$. The control coefficients are sharp for the sign theory and for $\kappa\ge1$. The order $N^2$ is sharp for every fixed positive $\kappa$. No optimal coefficient below 1 or matching lower bound on the pure minima is asserted. For pure SU($n$), the background alone is flat via the clock and shift pair, so the trial cost is already an excess. The pure assertions use a sign choice of flux specified with each construction. Reversing either plane orientation changes the corresponding sign without changing the action.

## Sign theory

Multiply the corrected plaquettes on a 12 plane. Each link occurs twice and the product is $-1$. At least one plaquette costs 2. There are $N^2$ disjoint planes. The independent 34 plaquettes cost at least $2L_1L_2$ by the same argument. All positive links attain both bounds simultaneously with zero mixed cost. The single 34 background attains just its own bound. This proves the claimed difference. The argument also works with no background. A single background-free classical sheet has Boltzmann weight $e^{-2\beta N^2}$ relative to the trivial field. Partition functions require a separate entropy estimate.

## Two adjoints at finite coupling

At each vertex choose a frozen orthonormal pair $e_1,e_2$ in the adjoint, with the third direction fixed by their cross product. The common stabilizer in SU(2) is its center. Use
$$
 S_H=\kappa\sum_{\ell=xy}\sum_{a=1}^2
 (1-e_a(x)\cdot\operatorname{Ad}_{U_\ell}e_a(y)).
$$
The frame can be fixed independently at each vertex by a lift of a rotation. In this gauge a link $(a,b,c,d)$ in unit quaternion coordinates costs $2\kappa(b^2+c^2+2d^2)$. Round it to the central sign of $a$ with either tie rule. The residual $q$ has real part $a'=|a|$ and $t(q)=1-(a')^2$. The link costs at least $2\kappa t(q)$. The same $t$ works for inverses.

On each 12 plane a plaquette has negative corrected rounded product. Its gauge price is $p=1+\operatorname{Re}(q_1q_2q_3q_4)$, with residuals in traversal order. Write $T=\sum t(q_i)$. For $T\ge1$ the links alone suffice. Otherwise, for each consecutive pair $u,v$,
$$
 1-\operatorname{Re}(uv)\le t(u)+t(v).
$$
Indeed, if the scalar parts are $a,b\ge0$ then $a^2+b^2\ge1$. The imaginary dot has magnitude at most $\sqrt{(1-a^2)(1-b^2)}$. The quantity $1-a^2-b^2+ab$ is nonnegative since $a^2+b^2-ab\le a+b-ab\le1$. Squaring and subtracting the radicand gives $(a^2+b^2-1)(a-b)^2\ge0$.

Apply $|1-AB|^2\le2|1-A|^2+2|1-B|^2$ to the two products. Thus $1-\operatorname{Re}\prod q_i\le2T$, giving $p+2\kappa T\ge2\min(1,\kappa)$. Select **only one** witness per plane, so no link payment is used twice. This also works at $L_1=2$ or $L_2=2$ since opposite edges are distinct link variables. For `Wall.frameStack` choose auxiliary unit signs and a single negative marker at the selected defect. Use the actual gauge prices and take $l=T$ there and zero elsewhere. The abstract defect hypothesis is then needed only at that witness, and the formal sum is bounded by the physical plane budget.

To subtract the background at small $\kappa$, let $b_N$ be the exact minimum of the two-dimensional 34 gauge and hopping energy. The 34 contribution is at least $L_1L_2 b_N$. In the 34-only problem repeat one minimizer over the entire large plane, with identity 12 links. All mixed plaquettes then cost zero. Adding just the 12 multiplier to this trial costs $2N^2$. This gives both bounds for the **difference** even when a thin background is suboptimal.

## A separate low-temperature check at finite hopping

Here is one deliberately conservative partition-ratio bound on $N^4$, at $\beta=8$ and $\kappa=10^6$, also valid for the sign theory at $\beta=8$. It addresses the possible gap between a classical minimum and a free energy. It does not extrapolate to the measurement couplings.

Write $U=sq$ as above. The sign is uniform independently of the hemisphere variable in Haar measure. Given all signs, write $D$ for the set of negative corrected sign plaquettes. After stripping the signs, a plaquette in $D$ costs $1+\operatorname{Re}q_p$. A positive one costs $1-\operatorname{Re}q_p$. For $X\subset D$, replacing its negative signs by positives changes the integrated weights by at most
$$
 \frac{W(D)}{W(D\setminus X)}
 \le e^{-16|X|}\,\mathbf E_{D\setminus X}\exp\left(4\beta\sum_{p\in X}\sum_{\ell\in p}t_\ell\right)
 \le (e^{-16}1.021^4)^{|X|}.
$$
The first step uses $1-\operatorname{Re}q_p\le2\sum t_\ell$, including the trivial case $\sum t_\ell\ge1$. There are at most six occurrences of a link. Given arbitrary other links, its gauge tilt has maximum-to-minimum ratio at most $e^{12\beta}$. In the region $t\le10^{-4}$ the exponential $e^{24\beta t}$ is at most $e^{.0192}$. The complementary conditional expectation is bounded by
$6\cdot10^{15}\exp(96+192-1600+.32)$
by integrating the denominator over the chord ball of radius $10^{-5}$ about 1, whose Haar measure is at least $10^{-15}/6$ by the $S^3$ cap formula. On this ball the hopping exponent is at most $.32$. The two estimates sum to less than $1.021$. Successive conditional expectations bound the product. For signs alone the moment factor is 1.

The sets $D$ are cubically closed mod 2. Split them into components joined by common cubes. Each component is closed because all negative faces of a given cube are connected. The six plane parities classify closed plaquette signs modulo link coboundaries. For example, tensor the four circle cellular chain complexes over $\mathbb F_2$, each split into one homology generator in degrees 0 and 1 and contractible pairs. Degree two leaves just the six coordinate tori. Each allowed $D$ has the same number of sign preimages, the kernel size of the coboundary map.

Remove the union $X$ of components with a nonzero parity vector. The remainder is in sector 00. Every removed component has at least $N^2$ faces since homologous planes have equal parity. In the double sector $|X|\ge2N^2$ by counting 12 and 34 faces separately. For any specified $X$, deletion is injective on the allowed sets. Each root has at most $80^j$ connected sets of size $j$ by a plane rooted spanning tree encoding with at most $4^j$ shapes and 20 neighbor choices per edge. An ordered list of removed components with total size $m$ has at most $2^m$ size compositions and at most $(6N^4)^{m/N^2}\le4^m$ root choices for $N\ge2$. Hence
$$
 Z_{12+34}/Z_{00}\le\sum_{m\ge2N^2}(640 e^{-16}1.021^4)^m.
$$
Changing a single stack gives $Z_{34}/Z_{00}\ge e^{-16N^2}$ pointwise. As $640\cdot1.021^4<e^7$, this yields
$$
 Z_{12+34}/Z_{34}\le \frac{e^{-2N^2}}{1-e^{-9}}.
$$
This example establishes suppression at a finite coupling with the same background in both ensembles. It does not establish a Wilson-loop tension limit or suppression for every positive hopping. In the sign theory with no background one may also use Note A section 3 directly.
