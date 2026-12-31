# Reconstructing the SU(2) seed

This appendix develops the initial cover formulas used in this package. The numerical overlap generator follows Canli. Read PROOF.md for the conditional improvement and second doubling.

## Fourier coefficients and the smoothing inequality

Let $n=2j$ and $d_n=n+1$. The class measure is $2\sin^2\theta\,d\theta/\pi$, the character $\sin((n+1)\theta)/\sin\theta$. Integrating against the Wilson weight $e^{\beta\cos\theta}$ gives
$$
c_n=I_n(\beta)-I_{n+2}(\beta)=2(n+1)I_{n+1}(\beta)/\beta,
\quad c_0=2I_1/\beta,\quad u_n=I_{n+1}/I_1 .
$$
In particular $(\log c_0)'=I_2/I_1=u_1$. Each consecutive ratio $r_k=I_{k+1}/I_k$ for $k\ge1$ obeys
$r_k'=1-r_k^2-(2k+1)r_k/\beta$ by the Bessel recurrences. It starts as $\beta/(2k+2)+O(\beta^3)$ and stays increasing, since at a first zero of the derivative the second derivative would be strictly positive. The ratios decrease with $k$ by the same first-crossing argument. Thus $u_n\le u_1^n$ and each $u_n$ increases. Also $\rho(\beta)=c_0(2\beta)/c_0(\beta)^2$ increases by log convexity. Consequently the nonnegative majorants below hold up to their right endpoints.

Write $D_a=\prod_\ell u_{n_\ell}$, $E(a)=\sum n_\ell$ and $W$ for the normalized spatial weight, possibly twisted. Let $\widetilde K$ have positive multipliers $\widetilde D$ and symmetric nonnegative kernel. For any orthonormal spin basis sets $A,B$,
$$
\sum_{a\in A,b\in B}D_aD_b|W_{ab}|^2\le
\sup_U\sum_{a\in A}D_a|a(U)|^2
\sup_{b\in B}D_b/\widetilde D_b\ \langle W,\widetilde K W\rangle .
$$
After paying the multiplier ratio, complete the sum in $b$. For fixed $a$, the real part of $\bar a(U)a(V)$ is at most $(|a(U)|^2+|a(V)|^2)/2$. The measure $W(U)\widetilde K(U,V)W(V)\,dU\,dV$ is nonnegative and symmetric, so the two terms integrate equally. Taking the supremum after summing in $a$ proves the displayed version. In the actual application we retain the integral of the diagonal and use the conditional bound in PROOF.md. Monotone convergence on the squared coefficients justifies exhaustion. In Lean, `smooth_integral` handles the symmetric integral estimate with the integrability and symmetry equality explicit.

The generating series of SU(2) characters is $(1-2x\cos\theta+x^2)^{-1}$. Differentiating $x$ times that series gives
$$
\sum_{j\ge0}(j+1)x^j\chi_j(\theta)
=\frac{1-x^2}{(1-2x\cos\theta+x^2)^2}.
$$
For $u_1\le x<1$ it is positive, as is the product averaged over site gauges. Its multipliers are $x^{E}$. Put $G\ge\max_m\int W_m^2$ and $s_{E,m}=\sum_{E(b)=E}|(W_m)_{0b}|^2$. A valid choice, with any finite test set $X\subset[u_1,1)$, is
$$
B_n=\min\left(G,\ \min_{x\in X}x^{-n}\left[\max_m\sum_{E\le10}x^E s_{E,m}+x^{12}G\right]\right).
$$
The first option follows by taking the product kernel limit $x\uparrow1$ and using Parseval, including for the conditional estimate. All energies are even, by the parity of the singlet at every site and bipartiteness. If $\kappa_E$ bounds the weighted diagonal in a single sector, the contribution with both energies at least six is at most
$$
\sum_{E=6,8,10}\kappa_E(u_1^EB_E+u_1^{E+2}B_{E+2})+T_{12}G.
$$
Partition by smaller energy. Use the second term for the opposite ordering with unequal energies. There is no second copy of the diagonal.

## Finite shells

cert/cond.hpp solves the seven tree edges from the 17 free parity bits on the doubled-edge cube. Every remaining spin tuple is obtained by adding pairs in nondecreasing edge order. At a vertex fuse labels $i,j$ into $|i-j|,|i-j|+2,\ldots,i+j$ once each. The multiplicity of zero in the full product is the invariant dimension. Multiply these dimensions over the eight vertices.

Suppress each bivalent chain, whose labels must agree. Each chain retains one Peter–Weyl dimension factor in the squared norm. Even chains connect sites of the same color. Contracting their two legs against a unitary costs at most another factor $d_n$ in squared norm by Cauchy–Schwarz. The odd chains join opposite colors, so all remaining contractions together cost at most the product of the two tensor norms. An isolated cycle costs $d_n^2$ by the character bound. This proves the shell majorant used by the enumeration.

The neutral multiplicities at energies 4, 6, 8 and 10 are 54, 368, 6,423 and 74,712. The 79 aggregate rows, including the vacuum, are generated afresh. One can average the three bounds obtained by permuting the axes with the entire problem. All three are uniform in the twist. This permits division by three in classes 1 and 2 even when a greedy choice depends on the ordering.

## Independent estimate for the high block

cert/high.hpp bounds $T_{12}$, the supremum of the diagonal with **squared** multipliers restricted to $E\ge12$ in one flux sector. Indeed $2D_aD_b\le D_a^2+D_b^2$ and completeness give the term $T_{12}G$. Use a bipartition of the doubled cube. At fixed edge labels, the diagonal summed over intertwiners is
$$
\left(\prod_e d_{n_e}\right)\operatorname{Tr}(P_{\rm black}U P_{\rm white}U^*).
$$
Here $U$ is the product of edge representation matrices oriented from black to white, with duals absorbed by unitary identifications. The two projections are onto tensor products of vertex invariants. The trace is at most the black rank alone. Require singlet parity on white vertices. Dropping their other constraints only enlarges the bound.

For each allowed parity pattern, group by the numbers of incident odd edges at black vertices. At each black vertex the polynomial coefficient for total label $h$ sums $\prod (n_e+1)u_{n_e}^2$ times the singlet multiplicity. Multiply the vertex polynomials, saturating degrees at the cutoff. The last bin bounds all degrees above and including that cutoff. Labels $n\ge8$ use the Bessel series inequality $(n+1)u_n(x)\le(x/2)^n/n!$ from termwise comparison with $I_1$. Their sum of squared dimension-weighted multipliers is at most $R=((x/2)^8/8!)^2/(1-(x/18)^2)$. On $l$ edges add $lR(R+\sum_{j<8}d_j^2u_j^2)^{l-1}$ by dropping both projections.

## Numerical inputs and scope of independence

canli.json lists nine source files, all pinned to [Canli commit f81981c](https://github.com/arhancanli/yang-mills-mass-gap/tree/f81981ce12f300b2d2bbd07cade68eb933ec13e2/seeds). No shell table, overlap, minor, partition estimate or numerical certificate is downloaded. The mathematical dependencies include Canli's [second reduction](https://github.com/arhancanli/yang-mills-mass-gap/blob/f81981ce12f300b2d2bbd07cade68eb933ec13e2/seeds/v2/SEEDS2.md), [layer formulas](https://github.com/arhancanli/yang-mills-mass-gap/blob/f81981ce12f300b2d2bbd07cade68eb933ec13e2/seeds/v3/SEEDS3.md) and [rounding analysis](https://github.com/arhancanli/yang-mills-mass-gap/blob/f81981ce12f300b2d2bbd07cade68eb933ec13e2/seeds/v3/interval/INTERVAL.md). The last supersedes the older rounding allowances. The low-layer generator is a source replay with changes in layers.py. The C++ assembly, shell counting, Poisson bound and bipartite parity estimate are separate from Canli's assembly. This is independence of numerical inputs with shared mathematical and software dependencies.

## Low layers

On the periodic $2^3$ slice use the electric form $M=\sqrt K W\sqrt K$. Choose a perpendicular axis. Two $2^2$ layers have four faces each. Open spins $p_x$ at sites label one inter-layer bond. For a state of energy at most ten, some direction has total label at most two since the three directional sums are even. If two parallel bonds each carry one unit, the vertical flux is odd. This cannot occur in a neutral column. For a neutral column one bond is therefore empty, up to translation. For blocks, enumerate the two ordered triples of even directional energies with the required totals. A zero component cannot carry odd flux. Try each order of the states and each choice of vertical axis. Require a zero vertical component for the first state and at most two for the second with zero vertical flux. Require the first total to be 2, 4 or 6 and the other at most 8, 6 or 4 respectively. When the first total is six the second must have nonzero vertical energy in this enumeration. The pinned function `slice3.total` rejects a feasible pair of energy triples if this search fails. The empty vertical bond of the second state follows by parity as for the column. This selection avoids an unsupported use of the one-open-bond formula on two occupied bonds.

With $a,b$ the layer states, $V$ the layer weight and $I,I'$ the open and closed bond bases, orthogonality on the vertical links gives
$$
 W_{0t}=\sqrt{\prod_x(p_x+1)}\sum_{I,I'}\epsilon_{I'} K_I K_{I'} X_{II'}(a)X_{II'}(b),
 \quad X_{II'}(a)=\int V a\phi_I\phi_{I'} .
$$
Here $K_I$ is the product of the horizontal multipliers and $\epsilon$ is the cut phase of the closed bond. Magnetic twists are within $V$. Put the other state's layer functions into the two $X$ factors for a block with its first state horizontal. Rotate the twists with the axes. Moving cuts multiplies a fixed link-label basis element by a unit sign. Whole shells or squared entries are unchanged. The four leading strings use one common ordering for rows and columns. For the 16 entries this is the same nested list of pairs of closed states with total energy two and first-axis odd flux.

Expand $V$ as two products on alternating squares, each acting on disjoint links. Insert the complete intermediate invariant basis, with the two pairings of four legs at a site related by the usual unitary SU(2) recoupling coefficients. The finite face cutoff bounds the intermediate labels by triangle inequalities. The absolute truncation in a missing pair sum is at most $\sqrt{d_p\tau_a\tau_b}$ by Cauchy, with $d_p=\prod(p_x+1)$ and $\tau$ the corresponding missing weighted norm. Complete one layer basis before subtracting kept squares, evaluate the resulting $V^2$ integral with the doubled coupling, and for two high labels use the remaining weighted diagonal. For derivatives use $0\le u_j'\le j u_j/b$, obtained from the Bessel recurrence, and differentiate the layer factors. The exact column counts and the directional block coverage test of the generator are required. The $W_{0t}^2$ and squared error divided by its electric multiplier are retained separately in this run. They supply $s_{E,m}$ without dividing a whole shell by its largest multiplier. The charged $E=2$ column vanishes by center symmetry.

### Numerical error budget

The layer tables use binary64 with a second sum of absolute majorants. In the 6j coefficients the alternating Racah sum after factoring is evaluated in checked 128-bit integer arithmetic. For any term with at most $k$ roundings use $\gamma_k=1.01 k\,2^{-53}$ in the range of the generator. Multiply the absolute polynomial by $\gamma_k$, including the rounding of the absolute polynomial itself in the upward allowance. The input Bessel weights and their derivatives come from Arb. The generator reads them at 512-bit working precision before conversion to double. The assumed floating point model and operation counts are those of Canli's interval analysis, including ordinary dot products in NumPy, SciPy and BLAS, normal-range arithmetic, and no unsafe reassociation. The reported overlap error absorbs the absolute majorant by
$\sqrt{\tau_a\tau_b}+\gamma h_a h_b\le\sqrt{(\tau_a+\gamma h_a^2)(\tau_b+\gamma h_b^2)}$.
The new nonnegative column sums use the same summation allowance. The mixed sum is raised by a multiple of the product of the two norms before the positive trial parameter is applied. The production layer calculations are distributed across hosts. The exact checks in audit9.py are independent tests of the recoupling arithmetic. The C++ bounds have paired runs. The layer generator itself is outside those paired runs. The main and doubled layers use face cutoffs 9 and 10 respectively. The doubled layer retains a closed basis through energy 10 and pair cutoff 8. Its auxiliary doubled-weight error gate is 0.4. The actual error enters the norm bounds through the full factor $1+\delta_2$ in both places where it is used.

For a face cutoff $m$ let $x=\sum_{j>m}(j+1)^2u_j/\min f$. The generator increases the finite sum by $10^{-20}$ before division. By the factorial estimate above this covers $j\ge34$ even at $b=4.08$. For eight faces $\delta=(1-x)^{-8}-1$ bounds the pointwise error relative to the exact weight, including when a cut is moved. Analogous factors enter the layer norms at $2b$ and rings of up to four layers. The C++ reader increases the allowance by another factor 1.01. Here is why the extra terms used for switching from truncated to exact columns and blocks suffice.

* In a fixed orientation the $L^2$ error is bounded by $\delta\sqrt G$. With a different orientation for different states, sum the three squared Bessel bounds separately. This gives $\delta\sqrt{3G}$ for the column and the additional $u^{E/2}$ for its weighted version. For an $(E,F)$ block complete the second index and use the shell supremum for the first. Even allowing every ordered permutation gives $\delta\sqrt{6\kappa_E u^F G}$. For $E=2$ use $16u^2$. The leading string entries individually cost at most $4\delta\int W$, bounded by $5\delta$ with the tested vacuum bound.
* The derivative columns use $2(\partial_b+24u)$ on the weight. To bound differentiation of the cut error, expand the product difference by the nonempty sets of omitted factors. Relative to the full weight the sum of absolute bounds is at most $(1+x)^8-1\le\delta$. For $0.951\le b\le1.02$ the omitted series beginning at label 10 has successive weight ratio at most $0.051$ by the Bessel series. The first and second label moments divided by the tail are bounded by 11 and 125. Each omitted derivative costs at most $j/b$, the second at most $(j/b)^2+3j/b+4$ by the ratio recurrences. Each retained full factor costs at most 2 and 5 for these derivatives. For the omitted-set expansion the mean size is at most 1.01 and the second factorial moment below 0.01 since $x<10^{-6}$ here. Thus the first absolute derivative is below $65\delta W$, the second below $10^4\delta W$. These estimates include the signed twists. The code uses $200\delta$ for the derivative column, and $200\delta,20000\delta$ for the vacuum derivatives with $\int W<5/4$.
* For $G$ use $\rho^{24}$ times the upper untwisted cube integral at $2b$. Each twist can only lower this integral by reading an incident axis and dropping its temporal phases. For the energy-four and string diagonals use the doubled-coupling overlaps with the same prefactor and an upward face correction. Each real squared matrix element is combined with its norm error before truncating a complement. No equality of the layer truncations under axis permutations is required.

## Recombination

Use cert/su2.cpp. Write $a=M_{00}$, $c$ for the rest of the neutral column, $J$ for the neutral complement. The squared Hilbert–Schmidt majorant on that complement contains the 44 block once, the 46 block twice, both 4 against 8-or-higher strips and the smoothed high block. A 4 against 8-or-higher strip is bounded by $u^{12}$ times the energy-four squared-weight diagonal, or by $\kappa_4 u^8 B_8$. A 2 against 10-or-higher strip uses $u^{12}$ times the string diagonal or $16u^{12}B_{10}$. Projected complement diagonals are sums of squares.

Take $\sqrt K v=1+\alpha Y$ with $Y$ the signed sum of the 24 unnormalized plaquette characters. The norm squared is $1+24\alpha^2/u^4$. Differentiating $W$ gives $(Y/2-24u)W$. Thus the first two moments of $Y$ are $2(a'+24ua)$ and $4(a''+48ua'+(24u'+576u^2)a)$. This gives the trial quotient $r$. For $H=\|Mv\|^2/\|v\|^2$ use the explicit column through energy ten and $u^{12}((1+48\alpha)^2G-|\int W(1+\alpha Y)|^2)$ for the higher numerator. Interlacing gives $\lambda_2\le\mu=\|J\|_{\rm HS}$. The spectral expectation of $(M-\lambda_1)(M-\mu)$ is nonnegative, so $\lambda_1\le(H-\mu r)/(r-\mu)$ when $r>\mu$. The bound decreases in $r$ when $H>\mu^2$. Both inequalities are checked before selecting the best trial.

For the other neutral eigenvalues, interlacing directly bounds their fourth trace by $\operatorname{Tr}J^4\le\|J\|_{\rm HS}^4$. In each single-axis sector write $M$ with leading block $A$ on the four strings, off-block squared norm $V$ and complement squared norm $H_1$. Squaring blocks gives a fourth trace at most
$$
 (\|A^2\|_{\rm HS}+V)^2+(H_1+V)^2+2V(\|A\|+\sqrt{H_1})^2.
$$
For each of three two-axis sectors and the single three-axis sector use the squared second trace. The three-axis minimum energy is six. The program sums the seven charged sectors with the neutral one and maximizes over twists of each Hamming weight.

On lengths $(4,2,2,2)$ label the directions $t,x,y,z$. For fixed $yz$ twist $j$, read along $x$. Fourier inversion in $xy,xz$ projects just the $y,z$ fluxes. Squaring the sector second traces and applying Parseval gives the average of four squared small-box traces. In each sector $\operatorname{Tr}T^4=(\operatorname{Tr}T^2)^2-2 e_2(T^2)$. The latter correction can be bounded below by twice a sum of squared principal $2$ by $2$ minors of $T$, by compression interlacing and Cauchy–Binet. Canli's ring code uses pairs of parallel strings, the vacuum paired with their product or an adjoint string, and the vacuum paired with each of 16 transverse and 32 other faces. All pairs lie in a common projected sector. Every diagonal of a positive compression has lower bound zero. Clip each diagonal lower endpoint at zero before forming products. layers.py applies this repair in the source before generating the data. The reader deducts the lower endpoint of $0.99999 R_{1,\rm repaired}-10^{-9}$ and tests positivity. Doubling $y$ projects $z$ by the remaining $yz$ twist. With four upper traces $z_i$ the resulting log upper is
$$
 \log\left((A_0^2+A_1^2)/2-R_2\right),\qquad
 A_j=(z_j^2+2z_{j+1}^2+z_{j+2}^2)/4-R_1(j).
$$
The new second correction is proved in PROOF.md. The number immediately after the log upper in each node line is the log estimate without either correction.

## Lower bound and interval extension

For a positive block matrix with vacuum entry $a$, off-diagonal column $c$ and complementary block $J$, write $j=\|J\|_{\rm HS}<a$. For the top eigenvalue $\lambda\ge a$, expand $c^*(\lambda-J)^{-1}c$. Since $0\le J^k\le j^{k-1}J$ for $k\ge1$ this gives
$$
 \lambda\le a+\|c\|^2/a+c^*Jc/a^2+\frac{(c^*Jc)j}{a^2(a-j)} .
$$
This strengthens the last term of the pinned formula. lower.py makes both substitutions and checks separation. The extra positive terms kept in the fourth-trace remainder are harmless by interlacing. The square vacuum and the face moments used in subtractions are enclosed by balls with the symmetric tail allowance of the pinned formulas. Open and periodic estimates use their indicated lower or upper endpoints.

Set $\Delta=4u^5$. In one direction the trial function $W_B/\sqrt W$ on spatial faces uses $B=b+\Delta$. Its trace-power lower bound is the fourth power of the partition with one open step and end weights $W_B$, divided inside that power by the slice partition with weight $W_B^2/W$. Iterate in all four directions. Writing $I$ for the open step, $L$ for **unnormalized** logs and $b_i=b+i\Delta$, the result is
$$
 L(4^4;b)\ge256L(I^4;b_2)-256L(I^3;b_3)-64L(I^2 4)-16L(I4^2)-4L(4^3;b_2).
$$
In $I^2 4$ the two open directions span faces at $b_2$, all others at $b_3$. In $I4^2$ the two periodic directions span faces at $b_3$, the others at $b_2$. The trial shift at each step applies to faces tangential to the new cut. Each face is tangential twice. The code restores the face constants and finally subtracts $1536\log c_0(b)$. The open four-cube uses positive squares of retained boundary amplitudes. The open three-cube is a sphere, the ring a fourth trace of the character fusion matrix. The two remaining terms use the same vacuum resolvent estimate on a ladder and a square. The squared complement norm on the square can also be bounded by $\widehat Z(4,4,2)-a^2-2\|c\|^2$ using the uniform bound $1.032$ for $b_2\le1.03$ proved in PROOF.md. lower.py checks the resolvent denominators and uses ordered Arb endpoints for extrema.

Between nodes use the chord of the upper **unnormalized** logarithms and subtract $768\log c_0$ by its supporting line at the left endpoint. Add only the positive slope times the cell width. Subtract the left normalized log lower on $4^4$ using monotonicity. The node log ceilings are first rounded up to multiples of $10^{-12}$. Cell widths are 50 millionths except on $[1.014,1.016]$, where they are 10 millionths. verify.py reconstructs the cover and checks the first rejected cell.

### Domain checks for the larger nodes

guards.py regenerates the 28 sets of binary64 weight inputs at both working precisions, checks the conversions against the balls and compares their hashes. It also checks the factorial tail through argument 4.08, the shifted denominator domain and the derivative majorants at every main node. The extra factor 1.1 in the imported ring cut allowance covers the needed exact untwisted rings by the three-dimensional estimates in PROOF.md, also bounding the absolute twisted integrals by dropping the cut via the sector reading.

For the derivative estimate write $r_k=I_{k+1}/I_k$. The continued fraction identity $r_k=x/(2k+2+xr_{k+1})$ gives
$$
 0\le r_k-r_{k+1}\le
 x\left((2k+2)^{-1}-(2k+4+x^2/(2k+6))^{-1}\right)<0.09x
$$
for $k\ge1$ and $0<x\le1.224$. The upper coefficient is largest at $k=1$ by inspection of its numerator and denominator after combining fractions. Since $(\log r_k)'=1/x+r_{k+1}-r_k$, the ratio $r_k(1.2b)/r_k(b)$ exceeds 1.17 throughout the main range. Thus $E^2K_I(b)\le23K_I(1.2b)$ for energy $E$ by maximizing $E^2/1.17^E$. Write $R=s_6(1.2b)/s_6(b)$ for the ratio of upper majorants used by the layer code. Here $R>3$ and $6+6.2R>12+\sqrt{23R}$. For a tail bounded by $u^{12}s_6(b)$ the two electric energies therefore cost at most $12+\sqrt{23R}$ in the root second moment measured against that majorant. The factor bounded by $u^{12}$ uses monotonic decrease of $E^2u^E$ above its cutoff, the other uses the just-proved comparison termwise in the majorized sum. For the column tails the first cutoff is at most 10, and low fixed energies in the split cost at most six. This gives slack in the inherited derivative allowance on the extended interval. The doubled nodes supply only nondifferentiated quantities.
