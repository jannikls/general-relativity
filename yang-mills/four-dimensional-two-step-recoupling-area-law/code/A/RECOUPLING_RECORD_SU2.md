# SU(2) on the doubled cube

## Result and observed loss

The 305 new cells join 1.016000 to **1.025049**. The largest defect ceiling is 0.054299724861. The next millionth gives 0.054300889333. With the common [lift](PROOF.md) the bounds on the extended interval are $m\ge0.006$ and $\sigma\ge0.000000551358$. The old first rejected cell had ceiling 0.054424227371. This comparison concerns the sufficient test, including cell widths.

The [recombination](src/su2.cpp) reads the length-four direction of $4\times2^3$ as time. In the invariant electric basis use twice-spin labels $\alpha_e$, $E(\alpha)=\sum_e\alpha_e$, $d_\alpha=\prod_e(1+\alpha_e)$ and $D_\alpha=\prod_e I_{\alpha_e+1}(b)/I_1(b)$. Write $u=I_2/I_1$. Each of eight spatial twists has a positive weight $W$. Decompose the matrix $\sqrt K W\sqrt K$ by three electric cut parities. The upstream low-layer and trial formulas and diagonal estimates are used with the changes below.

At 1.024 the squared Hilbert–Schmidt costs of the energy-six pair block, in units of $10^{-12}$, show where the old completion lost precision.

| Charged axes | Smoothed completion | Paired calculation |
|---|---:|---:|
| 0 | 5267044480 | 1775611579 |
| 1 | 9321789606 | 3629171623 |
| 2 | 4704330728 | 1539709952 |
| 3 | 11649756340 | 3098793314 |

The analogous trials for the 4 against 8 and 2 against 10 strips lost to the existing estimates here. See the gain and strip rows of [the receipt](logs/nodeA.su2).

## Exact product supports and interference

[The census](src/fusion.hpp) follows [the cycle enumeration](src/cond.hpp). Solve the seven tree edges over parity, distribute even increments up to energy ten, and compute every site multiplicity by the SU(2) tensor rule. Neutral multiplicities at energies 4, 6, 8, 10 are 54, 368, 6423, 74712. Use one flux representative per Hamming weight for **uniform** estimates over twists. Let $m_\alpha$ be the product of site multiplicities. At each node $D_\alpha\le u^{E(\alpha)}w_\alpha/1000$, where $w$ starts at 1000 and each label 2 or at least 3 multiplies it by 0.690 or 0.360 with upward integer rounding. The required ratios through label five are checked.

Expand $W=\sum_c W_c$ by the orthogonal Haar link spaces. A paired entry with labels $\alpha,\eta$ can only see
$$
c_e=|\alpha_e-\eta_e|,\ |\alpha_e-\eta_e|+2,\ldots,\alpha_e+\eta_e.
$$
Discard impossible site singlets by parity and the polygon inequality. All paired energies sum to 12, hence $c_e\le6$ by the endpoint singlet condition. Let $s_E$ majorize the sum of $\|W_c\|_2^2$ in energy $E$ and $G$ majorize the whole square norm. These are the unweighted vacuum-column projections and the doubled-coupling bound. All contributions are neutral under the three cuts. No energy-two term survives.

Fix a cutoff $C=6,8,10$.

1. For the low part fix $\alpha$. Group admissible $c$ by their labels outside its support. There the output $\eta$ equals $c$, so these groups have orthogonal outputs. For each group take the union $S$ of the touched edges inside the support. Complete the output sum by Bessel for each input basis vector $a$ after excluding all impossible channels. It suffices to bound the marginal of $\sum_a|a|^2$ on $S$. On a forest this marginal is constant by independent site gauge actions and has integral $m_\alpha$. On the remaining edges apply the fixed-label Peter–Weyl evaluation bound pointwise, then integrate the other edges. Thus the cost is at most $m_\alpha\prod_{e\in S\setminus F}(1+\alpha_e)^2$ for a maximum weight forest $F$. Cap also by the two whole-network pointwise bounds of the layer construction. Integrate the square of the grouped sum using orthogonality. Charge this cost times $w_\alpha$ once per distinct $c$ after taking $w_\eta\le1000$. Sum over $\alpha$ and take the maximum per energy. Applied to $s_E$ this gives $L$ in units $u^{12}/1000$.
2. Above the cutoff, enlarge each of the two spaces to the full link coefficient spaces. The product of their reproducing kernels on a link is $d_a d_b\chi_a\chi_b$ with single-link dimensions. Its convolution eigenvalue on compatible $c$ is $d_a d_b/d_c$ and otherwise zero. This follows by the multiplicity-one character rule and Schur orthogonality. Consequently for each $c$ sum $d_\alpha d_\eta w_\alpha w_\eta/(1000d_c)$ over compatible pairs. Take an upper integer maximum $r_E$ at each energy. The resulting high cost obeys
$$
H\le r_{12}G+\sum_{C<E<12}(r_E-r_{12})_+s_E.
$$
3. Repeat step 2 retaining only pairs with $\sum_e|\alpha_e-\eta_e|\le C$, obtaining $R$. Outside those pairs the low matrix vanishes identically. Cauchy–Schwarz on the common entries alone bounds the full squared norm by
$$
\frac{u^{12}}{1000}\left(L+H+2\sqrt{L\min(H,R)}\right).
$$
Here $L,H,R$ denote the upper bounds just constructed. Minimize over cuts per twist and then maximize over twists. Both the exact support restrictions and signed low-layer contractions precede the norm estimates. Interference within the retained support is bounded in absolute value.

The competing Poisson estimate uses $H_x\le x^{12}G+\sum_{E<12}(x^E-x^{12})s_E$ for $u<x<1$ and minimizes $H_x/x^F$ on the tested grid. Conditional chain multipliers at argument 8.32 are capped by $(603,227,57,10,2)/1000$. [The high tail](src/high.hpp) keeps the bipartite parity sum. The resolvent, trial and interlacing estimates on the neutral and single-string sectors are as in the layer construction. The reader chooses the least proved bound at each comparison.

## Two positive losses in doubling

Inside each projected sector subtract $2\|\wedge^2 M\|_{\rm HS}^2$ from the squared second trace. Any subset of distinct principal two-by-two minors in one orthonormal basis supplies a lower bound on this subtraction via squared determinants. The original ring estimates clip diagonal lower bounds to zero before multiplication.

On $(4,2,2)$ add the four vacuum pairs with long fundamental windings. They are in the same transverse sector, have distinct supports from the retained states and off-diagonal zero by the long cut. Even with the transverse twist, the adjoint static insertion is nonnegative by the long-time gauge projection with the adjoint at one site. Thus $\chi_1^2=1+\chi_2$ gives determinant at least $u^4Z^2$. Reading a short direction as time, the twist gives a sign on an electric sector. The untwisted trace is at most 1.034 and the neutral vacuum contributes at least one, so $Z\ge0.966$. Add $8u^8(0.966)^4$.

On $(4,4,2)$ add 16 long winding pairs similarly, giving $32u^8$. For plaquettes, tilt an entire orientation by $1+t\chi_2$ on each face. Relative to the normalized original weight the derivative of each convolution multiplier divided by that multiplier is at least $3u_2$ for the trivial label (equality), and at least 1 for every positive label since $n\otimes2$ contains $n$. Read one of those axes as time. The derivative of the kinetic product is bounded below in operator order by the sum of the per-face minima times the original product. Conjugate by $\sqrt W$, differentiate the trace power and use translation symmetry. As $3u_2<1$, this proves $\langle\chi_2\rangle\ge3u_2$. The vacuum–face determinant is at least $u^4 Z^2(1+3u_2-p^2)$.

The auxiliary doublings at 1.05 give 1.033979219772 and 1.034687806827 as upper bounds for the two three-dimensional shapes. At 1.10 the larger bound is 1.045240692110. Orientation monotonicity extends them downward. In the layer construction's string-pair argument use $r=0.185$, $D=1.035(1+3u_2(4.16)^2)$, $C_a=(r^a+r^{4-a})D+4r^4$ and $p=2(u(1.10)+\log(1.046)/(32\cdot0.06))$. Indeed $r^2>0.034$ and the orientation chord stays below 1.10. The full second subtraction in units $u^8$ is bounded below by
$$
4[64(1-C_1^2)^2+56(1-C_2^2)^2]+192(1+3u_2(1.016)-p^2)^2+32\ge590.631012545594.
$$

## Numerical domain and cover

Use main nodes 1.016, 1.018, 1.020, 1.024, 1.028. The last two, their doubles and 1.05 were generated on nodeC by [the pinned layer driver](layer/layers.py). It retains signed contractions with absolute majorants. Main cutoff 9 and doubled cutoff 10 refer to twice-spins. The doubled auxiliary cut check in the layer driver is relaxed to 0.8. The actual factor $(1-\eta/w_{\min})^{-4}-1$ enters the calculation, with $\eta$ the omitted sup bound. No small-error linearization uses 0.8. [Guards](layer/guards.py) check the tail from label 34 by $35(2.08)^{34}/34!$ times the geometric factor, below $10^{-20}$. The continued fraction estimate in the layer construction holds through 1.248 with coefficient 0.09, so the 1.17 derivative comparison and factor 23 still apply. For the differentiated main cuts the omitted weight ratio from label 10 is at most $(1.04/2)12/11^2<0.052$ by the Bessel series. Domination by a geometric tail on labels $10,11,\ldots$ still gives first and second moments below 11 and 125. The $200\delta$ and $20000\delta$ allowances in the layer construction therefore continue to apply. The auxiliary shifted trial uses $b+8u^5\le1.05$ and 1.035 for the square-complement bound. [The lower calculation](layer/lower.py) rounds each log down.

Interpolate the unnormalized numerator log by an upper chord, subtract the tangent lower bound for $768\log c_0$, take the worse endpoint of that affine bound, double it and subtract the left normalized log lower by monotonicity. This covers the full cell without assuming defect monotonicity.

The factor 1.035 is an auxiliary three-dimensional upper bound used in the shifted trial and the string estimate. It is unrelated to a new four-dimensional endpoint. The signed layer calculations use floating-point error budgets, including the inherited $9j$ estimates. The saved contraction output need not be bitwise portable. Check changes against the analytic error model and repeat the final outward rounding after regenerating inputs.
