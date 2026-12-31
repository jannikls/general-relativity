# SU(3) with the full twist average

The new cover consists of 72 closed cells from 2.385391 to **2.409227**. Its maximum ceiling is 0.054299865669. The last accepted and first rejected millionths give 0.054298522175 and 0.054300422666. The [infinite-volume implication](PROOF.md) gives $m\ge0.006$, $\sigma\ge0.000001129314$ throughout, including the inherited prefix.

## Comparing the losses

Each row uses the same interval $[b-10^{-5},b]$ of width ten millionths for a displayed right endpoint $b$. The first column of ceilings uses uniform shell bounds. The second uses second moments and interpolation to fourth moments. The last retains the fourth moments through the twist sum. Units are absolute defect.

| Right end | Uniform | Second moment | Fourth moment |
|---|---:|---:|---:|
| 2.385391 | 0.054313932106 | 0.035913878781 | 0.033335163033 |
| 2.400000 | 0.099110202792 | 0.046663530993 | 0.041166964249 |
| 2.430000 | 1.434556972588 | 0.271691459035 | 0.212784796944 |

[First comparison](logs/nodeA.three) and [final calculation](logs/nodeA.refined). At 2.43 these are all-shell estimates, with no doubled-coupling tail table. Ignoring the complementary block altogether would give a base expression of 0.028576871720 there. That expression is only a diagnostic. At 2.40 the uniform bound on the neutral complement is 0.131109360378 and its root mean square bound is 0.060689723457. Replacing the average of a power by a power of an average would be unjustified.

## From link data to a finite Fourier inequality

Use the vertex construction §§1–5 for the Haar splitting and positive vertex bounds. Write $t$ for the 24 link trialities, $q$ for spatial face trialities, and $P_t$ for the physical projection. In a diagonal block only $\partial q=0$ occurs. The boundary has rank 14, leaving $3^{10}=59049$ patterns on the spatial $2^3$ multigraph. Let $h(q)$ be the three mod-three intersections with the dual lines through the coordinate origins. For $m\in\mathbb F_3^3$ and $\omega=e^{2\pi i/3}$,
$$
P_t M_m P_t=\sum_{h}\omega^{m\cdot h} A_{t,h},
\qquad \|A_{t,h}\|_{\rm HS}\le a_{t,h}
=\sum_{q:h(q)=h,\ \partial q=0}\prod_v\Psi_v(q,t)^{1/4}.
$$
Indeed expand each spatial face by triality before introducing the twist. For a fixed $q$ the squared Hilbert–Schmidt integral has two conjugate slices. Expand Haar projectors in singlet bases and contract opposite ends by Cauchy–Schwarz. Split the coefficient at the four corners by Hölder. The two slices cancel the square root, yielding the indicated product over the eight vertices. This is the T2 table. No positivity of an individual signed expansion coefficient is assumed.

For fixed $t$ the supremum is bounded by $D_t=\sum_h a_{t,h}$. Orthogonality on the 27 twists gives the $L^2$ bound $E_t=\|a_t\|_2$ with counting norm on the coefficients and **normalized** expectation on twists. For the fourth moment form the Hilbert tensor square of the matrix-valued polynomial. Its coefficient at $s$ is $\sum_h A_{t,h}\otimes A_{t,s-h}$. Parseval and the triangle inequality give
$$
\mathbb E_m\|P_tM_mP_t\|_{\rm HS}^4\le
\sum_s\left(\sum_h a_{t,h}a_{t,s-h}\right)^2.
$$
This eliminates exactly all quadruples with unmatched sums of intersections before absolute values. The previous option used $D_t^2 E_t^2$.

For a positive $M$, $\|PMP\|_4=\|\sqrt M P\sqrt M\|_4$ by the nonzero spectrum, so the Schatten triangle inequality allows a sum over orthogonal pieces of $P$. Dominate individual resolved blocks by Hilbert–Schmidt norms. Apply Minkowski over $m$ within each flux and shell. [The enumerator](src/quart.cpp) uses the stabilizer of the electric flux, including conjugation. Reflections and permutations act invertibly on intersections and relabel the twists. The norm bounds are invariant after averaging. The multiplicities $1,6,12,8$ need no equality at fixed $m$.

For each flux take the vertex construction near blocks at weights through $4,2,4,0$ and shell cutoffs through 24. Up to 2.4 one may replace the unresolved tail by the square root of the kernel bound $c^{24}Z_3(2^3;2\beta)\sum k_t$. Above 2.4 resolve every shell. Let $N_0$ be the uniform near plus tail bound. For the resolved sum $X$ take bounds $E,H$ on its $L^2,L^4$ norms. Use the smaller of $E,H$ for $E$. Since $\mathbb E X^3\le EH^2$,
$$
\mathbb E(N_0+X)^4\le N_0^4+4N_0^3 E+6N_0^2E^2+4N_0 EH^2+H^4 .
$$
Minimize each valid norm separately over cutoffs. Add the separate nonempty all-neutral support bound G0 by Minkowski. This explains [refined.cpp](src/refined.cpp), including the use of the lesser of the convolution bound and the shell interpolation $\sqrt{D E}$.

## Two orthogonal doublings

Use the vertex construction's vacuum upper $T_k=1+Z_n+T_{\rm cl}-6ku(x)^4$, squared column bounds $V_4(k),V_r$, and restricted row bound $\lambda_4$. Here $k$ counts nontrivially twisted planes, $x$ is the left cell endpoint, and the subtraction uses the two wrapped planes with both fundamental orientations per twist. The dominant planar part in the 48 plaquette columns retains the signed three-class modulus. Put $V=V_4+V_r$ and
$$
B_m=T_k^4+4T_k^2V+2V^2,\quad
Q_m=(\sqrt{V_4\lambda_4}+\sqrt{V_r g_0(m)})^2 .
$$
With $g_f(m)$ the complementary Schatten norms, the fourth trace is at most $B_m+e_m$ where
$$
e_m=4(T_k+g_0(m))Q_m+\sum_f g_f(m)^4
$$
and the sum includes the 27 individual fluxes. This follows by squaring the vacuum block decomposition and using positivity for the two mixed quadratic forms. For the mean error maximize $T,V_4$ at $k=0$ (the column order is checked). Powers of $g_0$ in the first term are between zero and two, so its $L^2$ bound suffices. Use the fourth-moment estimates on the last sum.

Take the first doubling in $x$ and second in $y$, projecting the short transverse cuts and discarding the other electric phases by positivity as in the vertex construction §6. The upper functional is
$$
\mathcal D(S)=\mathbb E_{yz}(\mathbb E_{xy,xz} S_m^2)^2.
$$
Let $M_*$ dominate every $B_m+e_m$ via uniform bounds. Applying $a^2-b^2=(a-b)(a+b)$ twice gives $\mathcal D(B+e)\le\mathcal D(B)+4M_*^3\mathbb E e$. Take the minimum with the original uniform calculation. This is where the averaged estimate becomes usable despite the nested squares.

## Whole cells and arithmetic

For the denominator use the vertex construction §7 and [transfer analysis §5](../B/PROOF.md). The trial keeps 384 square and 768 rectangle characters. The lower log is $4L_3+4\log(1+384u^4(3u)^2+768u^6(3u^2)^2)$ at the left multiplier, with adverse terms in $L_3$ evaluated at the right. The pressure guard $\beta u<1$ holds through 2.43. For the numerator interpolate unreduced positive majorants as in the vertex construction §8. All new coefficient sums, their squares, convolutions and positive roots preserve monotonicity and logarithmic convexity in log multipliers by Hölder. Interpolate these at the common corrected parameter from [weights.hpp](src/weights.hpp), then recompute signed subtractions and optimize. No interpolation of a signed trace or of a measured endpoint is used.

The 2.43 node uses vertex construction's rational six-leg table and degree 5 and 7 product data. [inputs.cpp](src/inputs.cpp) checks 9916 rational-to-upper entries, the product bounds, coefficient and crude tails. [The Weyl calculation](vertex/engine/norm.py) uses the 96-point torus grid, exact after the degree-nine cut since $10\cdot9+4<96$. Its omitted term is bounded by the dimension-cubed sum. [The nodeA run](logs/vertex.log) uses MPFR upward decimal parsing and the inherited positive vertex engine. The 2.37 and 2.40 inputs are inherited. Checking an upper decimal against a rational requires the separate vertex construction argument that the rational itself bounds the appropriate invariant network.

The two shell enumerators take upward Arb fourth roots of padded entries, then use binary64 positive contractions. Eight factors each above $10^{-16}$ keep products and their squares normal. In the convolution rescale by a power of two and raise components below $10^{-50}$ to that floor, keeping the final squares normal. Each serial sum uses at most 59049 terms within an orbit and at most $3^{14}$ orbits per shell even discarding symmetry. Under the stated floating-point model the relative loss in the outer sum is below $6\cdot10^{-10}$, in the inner powers and roots below $10^{-10}$. Pad by $1+10^{-8}$ and round up in units $10^{-14}$. [The collector](quart.py) takes the largest of six results. This is mixed arithmetic.
