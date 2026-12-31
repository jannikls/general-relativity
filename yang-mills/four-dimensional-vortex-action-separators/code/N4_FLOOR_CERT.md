# An explicit growing range for the fundamental loop exponent

## Claim and quantifiers

Use the pure Wilson model of [the separator](SEPARATOR_THEOREM.md), with one primitive 34 flux. Put $\ell=1+\log N$. Take the infinite-plane limit through periodic, evenly tiled boxes, with $N,\beta$ fixed first. For normalized fundamental rectangular loops define $\sigma$ by the large-area lower exponential rate of $|\langle W\rangle|$ per lattice area (liminf, both sides growing). Zero expectation has infinite rate. Put $u=N^2\sigma$.

| rank parameter $n$ | sufficient $\beta$ for every $N\ge2$ | result |
|---|---:|---:|
| 2 | $625000 N^4\ell$ or larger | $u\ge e^{-11\beta}$ |
| 3 | $14500000 N^4\ell$ or larger | $u\ge e^{-5\beta}$ |

These are fixed-spacing lattice bounds proved on paper for this flux geometry. The two prefactors are sufficient conditions multiplying the entire size factor. They do not prove an all-size floor at fixed weak coupling. The proof uses the short trials in [the profile certificate](SU2_SU3_BPS_VORTEX.md). The role of Arb is to bound integrals and scalar constants. The [Lean index](PROOF.md) separates verified implications from analytic steps.

We first prove the estimate for rectangles on cell boundaries. At the end we explain how to handle arbitrary rectangles. For $n=2,N=2$ use the elementary single-stack comparison in section 7. Everywhere else take the following parameters.

| parameter | SU(2) | SU(3) |
|---|---:|---:|
| smallest $N_0$ used | 3 | 2 |
| $C,A$ in $\beta\ge C N^4\ell,\ u\ge e^{-A\beta}$ | 625000, 11 | 14500000, 5 |
| radius $R$, subcell side $mN$ | 1, $4N$ | 1.5, $7N$ |
| $\bar S$, cap on mean trial action | 10.044 | 4.445 |
| angular cap $h$, torus cap $b$ | .250002, .264 | .222224, .241 |
| $a$ in quiet threshold $\eta=a/\ell$ | .00059 | .00034 |
| fibre constant $f$, cross constant $K$ | 1.85, 28 | 7, 36.4 |
| entropy $C_e$, weight $\lambda$ | 15.4, 20 | 68, 22 |

## 1. Exact multiplication on one plaquette

Write $D(g,h)=|g-h|$ for normalized Frobenius distance and $L(g)=D(g,1)$. In a gauge to be chosen, write the old links as $b_j u_j$ with a flat twisted background $b$. Replace them by $V_j u_j$, where $V$ is the localized vortex with exterior $b$. Let $d_j=L(u_j)$ and $t_j=D(V_j,b_j)$. Use plaquette order $3^{-1}4^{-1}12$ with $1,4$ the outgoing $\mu,\nu$ edges at the low corner, $2,3$ the $\nu,\mu$ edges entering the high corner. Let $s$ be the new central factor, $s_0$ the old one. For any links $W$,
$$
 s\,{\cal P}(Wu)=
 [u_3^{-1}(W_3^{-1}u_4^{-1}W_3)]\,
 [s{\cal P}(W)]\,[(W_2^{-1}u_1W_2)u_2].
$$
By bi-invariance and $s_0{\cal P}(b)=1$,
$$
 L(s{\cal P}(Vu))\le L(s{\cal P}(V))+L(s_0{\cal P}(bu))
       +\sqrt{2n}\,(t_3d_4+t_2d_1).
$$
Indeed, the difference between two conjugations by $g,h$ has the norm of the commutator of $gh^{-1}$ and $u-I$. Diagonalize the former. Each off-diagonal entry carries a gap with $|\lambda_i-\lambda_j|^2\le2(|\lambda_i-1|^2+|\lambda_j-1|^2)$. The diagonal gap is zero. This proves the coefficient including normalization. For SU(2) it is exactly 2. See `Wall.splitLoop`, `Wall.transplant`, `Wall.eig` and `Wall.diagBound`. The 32 noncommuting Arb examples per rank and precision are regression tests.

## 2. A gauge on the closed subcell

Let $D=[0,mN]^2\times T_N^2$, $B=mN+1$, $c=m+1/N_0$. Write $A_{12},A_{34},A_M$ for sums of squared corrected plaquette distances of the indicated types, $2E$ their sum. Assume $E\le\eta$. The gauge may take values in U($n$). This is harmless even for SU($n$) links. After undoing it the new link differs from the original by left multiplication by a conjugate of $Vb^{-1}\in{\rm SU}(n)$. A common scalar choice of seam phases in $V$ and $b$ cancels, including on the wall.

### One fibre

Let $e$ be the sum of squared distances on a 34 fibre and $\delta=N\sqrt e$. At most 5% of plane vertices have $e>20 A_{34}/B^2$. Choose a base uniformly among the remaining vertices. Then $\delta^2\le40a/(m^2\ell)<.03^2$. Any rectangle of at most one period in each direction has corrected boundary distance at most the sum of its plaquette distances by peeling off faces with conjugations. Thus the two based period holonomies $P,Q$ obey $|PQ-\omega QP|\le\delta$, after orienting the flux, and a strip of width $j$ costs at most $\delta\sqrt{j/N}$.

After simultaneous conjugation align them with an exact pair $P_0,Q_0$ up to normalized Frobenius errors $p,q$. Use the resulting seam scalars on every fibre in both $b$ and $V$. Their cancellation leaves the final links in SU($n$). We use $p^2+q^2\le d_0\delta^2$.

* For SU(2), $d_0=.26$. Write $z$ for the length of the cross product of their imaginary parts. Expanding the quaternion anticommutator gives $4(1-z^2)\le\delta^2$. The orthogonal two-frame maximizing the dot sum is obtained from the two singular vectors. Its sum of singular values is $\sqrt{|\vec P|^2+|\vec Q|^2+2z}\ge2\sqrt z$. The squared distance sum is at most $4(1-\sqrt z)$. Divide by $4(1-z^2)$ using the limiting ratio at 1.
* For SU(3), $d_0=2.72$. Diagonalize $P$ with eigenvalues $\lambda_j$. Each column of $Q$ gives some eigenvalue within $\sqrt3\delta$ of $\omega\lambda_j$. Iterating such a choice on three indices gives a cycle. Length one or two would imply $|1-\omega^k|\le k\sqrt3\delta$ for $k=1$ or 2, impossible. Order by this three-cycle. Match the first eigenvalue exactly, and use the forward and backward neighbors to match the other two within $\sqrt3\delta$, hence $p^2\le2\delta^2$. In each column the other two gaps from $\omega\lambda_j$ are at least $\sqrt3(1-\delta)$, by the cycle estimate and the gap to $\lambda_j$. Off-cycle squared mass in normalized units is at most $\delta^2/[3(1-\delta)^2]$. Rounding the cycle entries to phases costs at most twice this, $q^2\le.72\delta^2$. Diagonal rephasing turns the monomial matrix into a scalar times the cyclic shift. The resulting exact pair is equivalent to the chosen seam pair up to scalars and conjugation.

We give details of seam smoothing because leaving a sharp jump would cost an extra power of $N$. On the periodic cover take a path from 0, first along 3, then along 4. Let $U(x,y),b(x,y)$ denote its two transports. Average
$$
 \Phi(x,y)=b(x,y)^{-1}k\,U(x,y)
$$
over lifts $x=i,i-N$ with weights $1-i/N,i/N$ and independently $y=j,j-N$ with weights $1-j/N,j/N$, where $k$ aligns the based pair. Denote the matrix average by $M$. A shift of $x$ by a period changes $\Phi$ by at most $p$. A period shift of $y$ costs at most $q+\delta\sqrt{|x|/N}$ by commuting the vertical period back to the origin across the strip. The central signs in the two transports cancel. The operator diameter of the four matrices is therefore at most $\sqrt n(1+\sqrt{2d_0})\delta$. Comparing with any one of them via the real part of an inner product shows $\sigma_{\min}(M)\ge1-\mathrm{diam}^2/2>.98$.

For an edge, compare $M(x)U_{\rm edge}$ with $b_{\rm edge}M(x+\hat\mu)$. Along 4 only the change in weights contributes. Its bound is the lift average of $(q+\delta\sqrt{|x|/N})/N$. The root sum of squares is at most $q+\delta/\sqrt2$, since the lift average of $|x|/N$ is $2(i/N)(1-i/N)\le1/2$. Along 3, weight changes cost $p/N$. The two lifted vertical tails partition the column, so their energies can be combined before taking the square root. Transport along the remaining vertical tail gives two complementary column strips of lengths $j,N-j$. If the column energy is $e_i$, Cauchy–Schwarz with weights $1-t,t$ where $t=j/N$ bounds their sum by $\sqrt{Nt(1-t)e_i}$. This calculation also applies at a seam, where the translated end lift with zero weight drops out. Summing yields at most $p+\delta/\sqrt6$ in root sum of squares. Finally polar projection is equivariant and $1/.98$-Lipschitz between these endpoint matrices. For $M=UH,M'=VK$ with $H,K\ge s I$, the real trace pairing of $M-M'$ against $U-V$ is at least $s|U-V|^2$, proving this bound. Hence
$$
 \sum_{34\ {\rm links}} d_j^2\le
 \frac{(\sqrt{d_0}+\sqrt{2/3})^2}{.98^2}\delta^2\le fN^2e.
$$

### Extension over the plane

From the base vertex use a comb along 1 then 2 at each torus point, extending the gauge by transport. Thus $d_2=0$. For a scalar sequence of nonnegative bond costs on a $B$-vertex path, let $F$ be their primitive. Then
$$
 B^{-1}\sum_{s,t}(F_s-F_t)^2
 \le \frac{\sum_j(F_{j+1}-F_j)^2}{2\sin^2(\pi/(2B))}
 \le .204 B^2\sum_j(F_{j+1}-F_j)^2.
$$
The first equality underlying this bound is twice the centered sum of squares. The path Laplacian eigenvectors are $\cos(\pi k(j+1/2)/B)$, with eigenvalues $4\sin^2(\pi k/(2B))$. The second bound uses $B\ge13$ and the monotonicity of $\sin x/x$.

A 1-link is bounded by the 12 strip from the base row to its row. A torus link is bounded by its base copy and the two mixed strips along the comb. In averaging the first mixed strip, summing over the destination row cancels the average over the base row. For the second strip the unused base column simply averages out. Apply the path inequality to each line of plaquette distances, paying $1/.95$ for restricting the base. The replicated base fibre costs at most $fN^2 A_{34}/.95$ on average, since the $B^2$ copies cancel the base average. Minkowski followed by Cauchy–Schwarz over the three contributions gives
$$
 \mathbf E\sum d_1^2\le .204 B^2 A_{12}/.95,\qquad
 \mathbf E\sum(d_3^2+d_4^2)\le
 (fN^2+.408 B^2)(A_{34}+A_M)/.95.
$$

## 3. Random translation and insertion

Take $\kappa_0=m-2R=m-n$. Move the trial center over the full available square of side $\kappa_0N$ in lattice coordinates and independently translate the torus coordinates over a **full period**. The square side is an integer. The mean trial action is bounded by $\bar S$. All wall links agree with $b$. A fixed torus edge has $\mathbf E t_i^2\le b/(\kappa_0 N)^2$, by Cauchy–Schwarz along the edge and integration over the translations. For a plane edge the corresponding bound is $hJ/(\kappa_0N)^2$, with
$$
 J=\frac\pi2\big[3+\log(4R^2 N^2+1/6)\big].
$$
Indeed use the angular variation along the edge and the uniform torus mean-square cap on $H$. For a unit segment the angle at center $(x,y)$ is the integral over $s\in[0,1]$ of $|y|/((x-s)^2+y^2)$. Integrate its square over all $x$ and $|y|\le RN$. Convolution of two Cauchy kernels gives $\pi/2$ times the double integral of $\log(1+4R^2N^2/(s-t)^2)$. Jensen on the numerator and $\iint \log|s-t|=-3/2$ give $J$.

Put $P=hJ/\ell,\ T=b/\ell$. For 12 only $d_1$ contributes. For 13 and 14 weight the $d_1$ summand by $1+\lambda$ and the torus summand by $1+1/\lambda$ in the squared estimate. For 23 and 24 retain only the torus summand. For 34 use weights 2 and 2. This gives
$$
 \mathbf E\|\mathrm{cross}\|_2^2\le 2E K\ell,\qquad
 K\ \ge\ {2n\over .95\,\kappa_0^2}\max\left\{
 .204 c^2[P+2T(1+\lambda)],\
 (f+.408 c^2)[(2+1/\lambda)P+2T]\right\}.
$$
Both entries decrease with $N$. For $J$ the derivative of its bracket in $\log N$ is below 2 while the bracket exceeds $2\ell$. The certified entries at $N_0$ are $(26.276,27.822)$ and $(35.811,36.211)$ rounded up.

Applying Minkowski also over the random choices, there is a position and gauge with action bounded by
$$
 S_1=\left(\sqrt{\bar S}+\sqrt a(\sqrt K+1/\sqrt{\ell_0})\right)^2,\qquad
 \ell_0=1+\log N_0.
$$
The background is unaltered on the boundary. The location of the new stack can be changed inside by center substitutions with identity wall data. No Jacobian of the field-dependent gauge is used.

For each fixed wall admitting such a quiet interior, integrate independent radius $r_0=10^{-5}N^{-2}$ balls around this new interior. There are at most $6c^2N^4$ plaquettes and $4c^2N^4$ links. Each plaquette distance changes by at most $4r_0$. A chord ball has normalized Haar mass at least $(r_0/3)^D$, with $D=4$ on the quaternion sphere and 18 in the SU(3) embedding. A maximal $r_0$-separated set in the unit sphere has cardinality at most $(1+2/r_0)^D$ by disjoint ambient balls, and translates of the covering ball have equal mass. Since the old normalized integral is at most 1, the ratio of new to old is at least $\exp[-(A-.001)\beta]$. The checked exponent before rounding is at most
$$
 S_1+4\cdot10^{-5}\sqrt{12Ac^2}+48\cdot10^{-10}c^2+
 \frac{4c^2D(\log 300000+2\log N_0)}{C\ell_0}.
$$
This is below 10.99146 and 4.99421 respectively. The Haar term decreases with $N$. Including fixed wall plaquettes on both sides does not change the ratio.


## 4. Entropy without a transverse seam loss

Use probability Haar and $z(t)=\int\exp(-t|U-I|^2/2)\,dU$. Let $V$ denote the total number of lattice vertices, and let the large plane have lengths $L_1,L_2$ in links. For the ensemble with only 34 flux,
$$
 Z(\beta)\ge z(6\beta)^{3V+1},\qquad
 Z(\beta/5)\le z(\beta/5)^{3V(1-1/L_1)}.
$$
For the lower bound fix a spanning tree to a flat twisted background by successive Haar substitutions. On the other links take independent deviations with density $e^{-6\beta L^2/2}/z(6\beta)$. Their mean is a real scalar times the identity by conjugation and inversion invariance, with scalar $s\in[0,1]$ by monotonicity in the coupling from zero. The expected cost on a face with $j$ free links is $1-s^j\le j(1-s)$. Each link occurs six times. Jensen applied to the integration density ratio proves the bound. There are four distinct link variables per face also at side 2.

For the upper bound fix just the 1-links off their closing seam to identity, a forest. Keep only the $1\nu$ faces off that seam. For each transverse bond this gives an open chain of $L_1$ variables with $L_1-1$ differences, all independently integrable. This uses a **large** direction. At each fixed $N,\beta$ the seam loss per vertex tends to zero as the plane grows.

For completeness the following elementary estimates bound $3\log[z(\beta/5)/z(6\beta)]$ by $C_e$. On a unit real sphere $S^d$, radial chord $x$ has density proportional to $x^{d-1}(1-x^2/4)^{(d-2)/2}$ up to 2. Bound its Gaussian integral against $e^{-t x^2}$ above by the full radial Gaussian and below by the same times $1-d/(4t)$, since the continued density factor dominates $1-x^2/2$ for $d=3,5$. For SU(2) use $d=3,t=\beta/2$ at coupling $\beta$.

For SU(3) sample the first column uniformly on $S^5$, at distance $x$ from the first basis vector. A determinant-one lift taking the vector to this column can be chosen in the complex two-plane spanned by them, with an auxiliary orthogonal vector in the collinear case. It moves the other columns by combined Frobenius distance $x$ as follows directly from the two-by-two SU(2) formula. Complete on the right with independent Haar $W\in{\rm SU}(2)$ fixing the first vector. Write $y$ for its $S^3$ chord, $b'=\sqrt2\,y$. For the full **unnormalized** squared Frobenius distance,
$$
 (x^2+b'^2)/3\le x^2+(b'-x)_+^2\le\|U-I\|_F^2
 \le x^2+(x+b')^2\le3(x^2+b'^2).
$$
Use the product sphere integral with Wilson divisor 6. The Gaussian ratios of inverse widths squared are at most 30 for SU(2) and 270 for SU(3). At coupling $6\beta$ the lower comparison retains at least .99 of the Gaussian integrals, since $\beta\ge625000$. Thus the entropy rates are bounded by $3(1.5\log30-\log .99)$ and $3(4\log270-\log .99)$, strictly below 15.4 and 68. The finite-plane seam error fits the slack for sufficiently large planes.

## 5. Quiet cells and reflection

Take $k=\lceil10000\sqrt\ell\rceil$ and a coarse cell of side $D_*=k(mN+1)+2$ lattice units. Place $k^2$ closed subcells of side $mN$ at starts $1+j(mN+1)$ in each coordinate for $0\le j<k$. The closed vertex sets are disjoint, including across reflected copies. Place a representative twist stack per coarse cell in the unused rim. Tile the large plane periodically with even counts in both directions. The no-quiet event in a cell means all of its designated subcells have total corrected action greater than $\eta$. Signed stacks may equally be moved by changes of variables if corrected energies move with them.

Here is the reflection estimate used below. Denote the Gibbs weight with a prescribed 12 center label in each cell by $G_s$, the background-only partition function by $Z_0$, and the cell count by $M$. For a subset $B_*$ of cells,
$$
 Z_0^{-1}\int G_s\prod_{c\in B_*}1_{\rm no\ quiet}(c)
 \le p_0^{|B_*|},\qquad
 p_0=\exp\{k^2[-(4/5)\beta\eta+C_e(c+.0001)^2N^4]\}.
$$
Here $c=m+1/N_0$ as above. The estimate also holds for empty $B_*$.

To see this directly, use the background-only measure. Write each local twist as its positive Boltzmann ratio and optionally multiply by the local indicator. Distribute the labels by successive Cauchy–Schwarz reflections in cell walls. Conditional on the links in the two opposite reflecting walls the halves factor, and their background weights are reflected copies because the 34 twist is tangential. Wall-only terms can be split evenly. A reflection in one large direction inverts the 12 phase. Use a checkerboard convention for the local functions, reflecting their coordinate system in every other column and row. Then the Cauchy–Schwarz bound is the geometric mean of the two reflected tilings.

For detail, first regard whole columns as labels. Divide each by its positive norm, the $M_1$-th root of the expectation of the tiling obtained by repeating that column with reflections, where $M_1$ counts columns. A maximizing arrangement of normalized columns persists under either half reflection because both reflected arrangements are bounded by the maximum. Among maximizers take a longest run of a single label. Cutting at its end and reflecting the half containing that run gives a run of length at least twice the smaller of the run and $M_1/2$. This forces a constant arrangement and maximum 1. Apply the same reasoning to rows in each repeated tiling. Zero norms follow by adding a positive constant and taking a limit. This proves the product of the $M$-th roots of single-label reflected expectations.

For a repeated label the total 12 twist is zero by alternation. Move the stacks away by center link changes, equivalent to solving a cochain equation on the large plane with zero total charge. The weight without indicators integrates to $Z_0$. With all indicators present, the total corrected action exceeds $Mk^2\eta$, because there is no overlap. Keep one fifth of the Boltzmann weight and apply section 4 to that integral. The volume per cell is $D_*^2N^2\le k^2(c+.0001)^2N^4$. This proves the estimate. Use reflected copies of the reference subcell positions with the local coordinate convention above. No invariance of the asymmetric rim under a single reflection is required.

The scalar conditions verified in `code/floor.py` are
$$
 .8Ca-C_ec^2>5,\qquad C_e[(c+.0001)^2-c^2]<1.
$$
The first surpluses are $262/45$ (about 5.8222) and $119$. After padding they exceed $5.80887$ and $118.89799$. For every larger $\beta$, the bracket in $p_0$ is at most $-3\beta/(C\ell)$, by substituting $N^4\le\beta/(C\ell)$. Hence $p_0\le e^{-20\beta}$ since $k^2\ge10^8\ell$ and $C\le14500000$. This disjoint arrangement avoids the factor four for overlapping closed cells in Note B.

## 6. Center averaging and bad wall data

Condition on all coarse wall links. Use conditional cell integrals $Z_j(b)$ with sector $j\in\mathbb Z_n$, excluding wall-only terms, and write $N_j(b)$ for the no-quiet part. Let $j_*$ maximize $Z_j$. Call a cell good if in this maximizing sector the conditional probability of some quiet subcell is at least $1/2$. Break ties by a fixed rule. On a good cell a fixed subcell is quiet with probability at least $1/(2k^2)$. Condition further on its boundary and all variables outside it. Whenever its interior admits a quiet completion, section 3 bounds the conditional ratio for inserting one primitive vortex by $e^{-(A-.001)\beta}$. Integrating gives
$$
 Z_{j_*+1}/Z_{j_*}\ge \delta_*=e^{-(A-.001)\beta}/(2k^2).
$$
The insertion can be moved to the cell's representative by changing interior links across a dual path. This argument compares conditional integrals, with no assumption that the optimizing gauge is measure-preserving.

For a nontrivial character, the normalized Fourier coefficient of the cell is at most $1-r$ with $r=\delta_*/4$. For two colors this follows from $(1-x)/(1+x)$. For three let the weights in cyclic order from the maximum be $a',b',c'$. The squared Fourier magnitude is $a'^2+b'^2+c'^2-a'b'-b'c'-c'a'$, at most $(a'+b'+c'-3b'/4)^2$ by `Wall.su3Gain`. Divide by the total, at most $3a'$. On a bad cell $\sum N_j\ge Z_{j_*}/2\ge\sum Z_j/(2n)$.

Here is the global accounting. Center link substitutions along the plane change a prescribed set of 12 stacks by any zero-total 2-cochain, by solving along a dual spanning tree. Use the same change on every torus copy. Mixed plaquettes are unchanged. For a fundamental loop the multiplier is the product of these changes inside the rectangle, up to convention of inverse. Therefore average over all sector assignments of total zero, with the compensating character of the sum inside. Insert the Fourier projector onto total zero. With normalized independent label averages the result is a sum of $n$ terms, each divided by $Z_0$, with character indices $j+1$ inside and $j$ outside, modulo $n$. In fact the total-zero restriction has probability $1/n$ under independent uniform labels. The conditioning factor $n$ cancels the Fourier projector’s $1/n$. This is the cochain version of the coarse-edge argument, and also works for a rectangle cutting through cells by classifying each representative plaquette by its actual location.

After conditioning on walls, take absolute values. Cells touching loop links can be discarded from the gain estimate by $|W|\le1$, retaining their full positive averaged weights. On every other cell carrying a nontrivial character the bound is $1-r+1_{\rm bad}$. Expand over the set of bad indicators. Given the walls, replace each such indicator times the averaged weight by at most $2n$ times the averaged no-quiet weight. The remaining integrals are bounded by section 5 applied for each label assignment. Thus a term with $q$ eligible cells is bounded by
$$
 (1-r+2np_0)^q .
$$
For fixed loop the exterior count tends to infinity, killing all terms with $j\ne0$. For $j=0$ the interior count is area divided by $D_*^2$ up to a perimeter error. This proves the estimate for arbitrary large rectangular loops along the lattice axes in any subsequential state obtained with these periodic boxes, and is uniform in the fixed position on the small torus.

## 7. Final scalar step and comparison with Note B

We have $D_*\le8kN$, $12p_0\le r$ and $1024 k^4\le e^{.001\beta}$. For the tail use $96 k^2\le e^{(20-A+.001)\beta}$, immediate from $k\le10001\sqrt\ell$, $\beta\ge625000\ell$ and the elementary exponential series. For the size bound use $\log\ell\le\ell$ and the checks in `code/floor.py`. Therefore
$$
 u\ge\frac{-\log(1-r+6p_0)}{64k^2}
 \ge \frac{r}{128k^2}
 =\frac{e^{-(A-.001)\beta}}{1024k^4}\ge e^{-A\beta}.
$$
This is also the implication in `Wall.floor`. For SU(2) at $N=2$ use single-plaquette cells. Compare [Misumi, Eq. (40)](https://arxiv.org/pdf/2612.00849#page=18), which gives the single-stack factor $\tanh(\beta N^2)$. Flipping one stack changes the action by at most $2N^2=8$. Every conditional sign ratio is between $e^{-8\beta}$ and $e^{8\beta}$. The normalized character is at most $1-e^{-8\beta}$, so center averaging gives $u\ge4e^{-8\beta}$. This covers the excluded case.

**Independent check of the source constants.** The function `old` checks Note B's two scalar envelopes, taking its reported $9.98,1.029,.6175$ as inputs. With the conservative $.23$ and $10^{-5}$ correction in the entropy estimate the worst-case quiet ratios exceed 1.01615 and 1.02115 respectively. For $N\ge2$ the offset length $\lfloor3.8N\rfloor/N$ is at least 3.5, by inspection through 3 and the floor loss thereafter. The angular log bracket has derivative below 2 and exceeds $2\ell$. Thus $(1+\sqrt K)^2/\ell$ is bounded by its envelope at 2. On the threshold, $d\log\beta/d\log N\le5$, so the correction proportional to $(1/N+1/N^2)(1.5\log(\beta/2)+.23)$ decreases. At higher $\beta$ it grows slower than the available linear budget. The ball logarithm divided by $\ell$ also decreases. With this majorant $\eta^{-1}$ and $k^2$ grow at most proportionally to $\ell$, so the logarithmic size checks hold at the smallest size as well. This is a scalar recheck, not a reconstruction of Note B's omitted order-two profile. The smaller constants above use fresh witnesses, revised entropy and a separate proof.

At exponent 11 the SU(2) sufficient coefficient is $1/576$ of Note B’s value, since $360000000/625000=576$. No such factor is asserted for SU(3). This is a sufficient value, with no optimality certificate. The SU(3) result uses $\beta=6/g^2$ and exponent 5. No step converts a trial action directly into a tension.


## 8. Correction to Note B's lower one-link estimate

Note B's embedded `const.py` uses `logz(x,low=True)` corresponding to
$$
 z(t)\stackrel{?}{\ge}\sqrt{2/\pi}\,t^{-3/2}(1-3/(8t)).
$$
The inequality fails. The SU(2) integral equals $2e^{-t}I_1(t)/t$ by the scalar-part density on the unit three-sphere. [entropy_check.py](code/entropy_check.py) evaluates this identity with Arb. At $t=100$ the proposed lower expression **exceeds** the integral by about $9.4332\cdot10^{-9}$. At $t=6\beta$ for $N=2$ on the two Note B thresholds it exceeds the integral by $1.9292\cdot10^{-39}$ and $1.2995\cdot10^{-43}$ respectively. Both precisions on [Run A](logs/entropy_A.txt), [Run B](logs/entropy_B.txt) and [Run C](logs/entropy_C.txt) gave the same signs.

A direct repair is
$$
 \sqrt{2/\pi}\,t^{-3/2}(1-3/(4t))\le z(t)\le\sqrt{2/\pi}\,t^{-3/2}.
$$
Indeed the $S^3$ chord integral is $(2/\pi)\int_0^2 e^{-t x^2/2} x^2\sqrt{1-x^2/4}\,dx$. The square-root factor, extended by zero, dominates $1-x^2/4$ on the whole half-line, and the Gaussian radial second moment is $3/t$. The resulting entropy correction at $6\beta$ is $-3\log(1-1/(8\beta))<10^{-5}$ throughout both ranges. This is the slack included by `old` above. Thus the two original scalar thresholds survive the correction under the trial inputs in section 7. The new proof in section 4 uses independent, more generous lower estimates.
